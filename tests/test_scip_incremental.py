"""Incremental answers must survive arbitrary bound relaxation and backtracking."""
import itertools
from pathlib import Path
import random
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import MixedIntegerLinearProgram
from scip_incremental import SCIPBinaryProgram
from scip_lazy import LazyBinaryProgram


class IncrementalSCIPTests(unittest.TestCase):
    def adapters(self, lp, **options):
        yield SCIPBinaryProgram(lp, **options)
        for callback in (False, True):
            yield LazyBinaryProgram(lp, lambda values: [],
                                    use_callback=callback, **options)

    def model(self):
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        lp.add_constraint(lp['x']+lp['y'] <= 1)
        lp.add_constraint(lp['z'] >= 0)
        return lp

    def test_all_bounds_with_interleaved_auxiliaries_match_exhaustive_lifting(self):
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        dimensions = lp.new_variable(integer=True, nonnegative=False)
        x, s, y, t = lp['x'], dimensions['S'], lp['y'], dimensions['T']
        continuous = lp.new_variable(real=True, nonnegative=False)
        q, z = continuous['Q'], lp['z']
        lp.set_min(s, 0)
        lp.set_max(s, 5)
        lp.set_min(t, -1)
        lp.set_max(t, 2)
        lp.add_constraint(s == 3*x+2*y)
        lp.add_constraint(t+s >= 2)
        lp.add_constraint(t-y <= 1)
        lp.add_constraint(z <= t+1)
        lp.add_constraint(4*q == 2*x+y)
        lp.add_constraint(q <= 0.5)
        points = [bits for bits in itertools.product((0, 1), repeat=3)
                  if 2*bits[0]+bits[1] <= 2
                  and any(s0 == 3*bits[0]+2*bits[1] and t0+s0 >= 2
                         and t0-bits[1] <= 1 and bits[2] <= t0+1
                         for s0 in range(6) for t0 in range(-1, 3))]
        states = list(itertools.product((0, 1), repeat=6))
        random.Random(7541).shuffle(states)
        for reuse in (False, True):
            for program in self.adapters(lp, reuse=reuse, cache_size=2):
                for state in states:
                    lower, upper = state[:3], state[3:]
                    for key, lo, hi in zip(('x', 'y', 'z'), lower, upper):
                        program.set_min(key, lo)
                        program.set_max(key, hi)
                    expected = [point for point in points if all(
                        lo <= value <= hi for lo, value, hi in zip(lower, point, upper))]
                    with self.subTest(adapter=type(program).__name__, reuse=reuse, state=state):
                        self.assertEqual(program.feasible(), bool(expected))
                        if expected:
                            answer = dict(program.extend())
                            self.assertIn(tuple(answer[key] for key in ('x', 'y', 'z')), expected)
        self.assertEqual((lp.get_min(x), lp.get_max(x)), (0, 1))

    def test_witnesses_survive_tightening_relaxation_and_switching_siblings(self):
        for program in self.adapters(self.model()):
            first = dict(program.extend())
            solves = program.statistics['solves']
            bit = first['z']
            setter, release = (program.set_min, 0) if bit else (program.set_max, 1)
            setter('z', bit)
            self.assertTrue(program.feasible())
            self.assertEqual(program.statistics['solves'], solves)
            # A successful cache lookup does not even discard the transform.
            self.assertEqual(program.statistics.get('transform_resets', 0), 0)
            setter('z', release)
            other_setter = program.set_max if bit else program.set_min
            other_setter('z', 1-bit)
            self.assertTrue(program.feasible())
            self.assertEqual(dict(program.extend())['z'], 1-bit)
            solves = program.statistics['solves']
            other_setter('z', bit)
            setter('z', bit)
            self.assertTrue(program.feasible())
            self.assertEqual(dict(program.extend())['z'], bit)
            self.assertEqual(program.statistics['solves'], solves)

    def test_unsat_fixings_are_reused_only_under_implied_bounds(self):
        for program in self.adapters(self.model()):
            program.set_min('x', 1)
            program.set_min('y', 1)
            self.assertFalse(program.feasible())
            solves = program.statistics['solves']
            program.set_max('z', 0)
            self.assertFalse(program.feasible())
            program.set_max('z', 1)
            self.assertFalse(program.feasible())
            self.assertEqual(program.statistics['solves'], solves)
            program.set_min('x', 0)
            self.assertTrue(program.feasible())
            self.assertEqual(dict(program.extend())['x'], 0)
            program.set_min('x', 1)
            self.assertFalse(program.feasible())
            self.assertGreater(program.statistics['conflict_hits'], 0)

    def test_initially_fixed_native_bounds_are_included_in_explanations(self):
        lp = self.model()
        lp.set_min(lp['x'], 1)
        for program in self.adapters(lp):
            program.set_min('y', 1)
            self.assertFalse(program.feasible())
            program.set_min('x', 0)
            self.assertTrue(program.feasible())
            self.assertEqual(dict(program.extend())['x'], 0)

    def test_limits_and_invalid_bounds_never_create_infeasibility_entries(self):
        for program in self.adapters(self.model()):
            with self.assertRaisesRegex(ValueError, 'binary bound'):
                program.set_min('x', 0.5)
            self.assertEqual(program.get_min('x'), 0)
            program.model.setRealParam('limits/time', 0)
            with self.assertRaisesRegex(RuntimeError, 'timelimit'):
                program.feasible()
            self.assertEqual(len(program._conflicts), 0)
            program.model.setRealParam('limits/time', 1e20)
            self.assertTrue(program.feasible())

    def test_invalid_native_values_cannot_enter_the_witness_cache(self):
        for invalid in (0.25, float('nan'), float('inf')):
            program = SCIPBinaryProgram(self.model())
            native = program.model

            class InvalidValues:
                def __getattr__(self, name):
                    return getattr(native, name)

                def getSolVal(self, solution, variable):
                    return invalid

            program.model = InvalidValues()
            with self.assertRaisesRegex(RuntimeError, 'nonbinary pivot'):
                program.feasible()
            self.assertEqual(len(program._witnesses), 0)

    def test_new_lazy_cut_invalidates_cached_witness_but_not_other_witnesses(self):
        for callback in (False, True):
            program = LazyBinaryProgram(self.model(), lambda values: [], use_callback=callback)
            first = dict(program.extend())
            z0 = first['z']
            setter = program.set_min if z0 == 0 else program.set_max
            setter('z', 1-z0)
            second = dict(program.extend())
            setter('z', z0)
            # Cut excludes the most recent witness; the first is still valid.
            coefficients, rhs = ({'z': 1}, 0) if z0 == 0 else ({'z': -1}, -1)
            spec, coefficients, rhs = program._normalize(coefficients, rhs)
            program.cut_pool[spec] = coefficients, rhs
            solves = program.statistics['solves']
            self.assertEqual(dict(program.extend())['z'], first['z'])
            self.assertEqual(program.statistics['solves'], solves)
            self.assertNotEqual(first['z'], second['z'])

    def test_clones_own_the_plain_model_and_preserve_mixed_column_names(self):
        for callback in (False, True):
            lp = MixedIntegerLinearProgram(solver='SCIP')
            lp.set_binary(lp.default_variable())
            integer = lp.new_variable(integer=True)
            extra_binary = lp.new_variable(binary=True)
            x, s, y, b = lp['x'], integer['S'], lp['y'], extra_binary['B']
            lp.add_constraint(s == 0)
            lp.add_constraint(x == 0)
            lp.add_constraint(y == 1)
            lp.add_constraint(b == 0)
            program = LazyBinaryProgram(lp, lambda values: [], use_callback=callback)
            self.assertEqual(dict(program.extend()), {'x': 0, 'y': 1})
            # The input belongs to its caller. Mutating it cannot change the
            # copied problem, its clones, or the meaning of their shared cuts.
            lp.add_constraint(x == 1)
            clone = program.clone()
            clone.set_min('y', 1)
            self.assertEqual(dict(clone.extend()), {'x': 0, 'y': 1})
            self.assertEqual(dict(clone.clone().extend()), {'x': 0, 'y': 1})


if __name__ == '__main__':
    unittest.main()

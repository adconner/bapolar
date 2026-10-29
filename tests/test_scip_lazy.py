"""Lifecycle and exact-cut oracles for both lazy SCIP execution modes."""
import gc
import itertools
from pathlib import Path
import sys
import unittest
import weakref

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import *
from scip_lazy import LazyBinaryProgram


class LazySCIPLifecycle(unittest.TestCase):
    def model(self):
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        lp.add_constraint(lp['x']+lp['y'] >= 1)
        lp.set_objective(lp['x']+lp['y'])
        return lp

    @staticmethod
    def separator(values):
        return [({'x': 1, 'y': 1}, 1)] if values['x']+values['y'] > 1 else []

    def test_all_binary_bounds_and_backtracking_match_direct_enumeration(self):
        for callback in (True, False):
            program = LazyBinaryProgram(self.model(), self.separator,
                                        use_callback=callback)
            for lower in itertools.product((0, 1), repeat=2):
                for upper in itertools.product((0, 1), repeat=2):
                    for key, value in zip(('x', 'y'), lower):
                        program.set_min(key, value)
                    for key, value in zip(('x', 'y'), upper):
                        program.set_max(key, value)
                    expected = any(
                        sum(point) == 1 and all(a <= b <= c for a, b, c in
                                               zip(lower, point, upper))
                        for point in itertools.product((0, 1), repeat=2))
                    self.assertEqual(program.feasible(), expected,
                                     (callback, lower, upper))

    def test_interleaved_integer_columns_preserve_pivots_bounds_and_clones(self):
        for callback in (True, False):
            lp = MixedIntegerLinearProgram(solver='SCIP')
            lp.set_binary(lp.default_variable())
            dimensions = lp.new_variable(integer=True, nonnegative=False)
            x, s, y, t = lp['x'], dimensions['S'], lp['y'], dimensions['T']
            lp.set_min(s, 0)
            lp.set_max(s, 5)
            lp.set_min(t, -1)
            lp.set_max(t, 2)
            lp.add_constraint(s == 3*x+2*y)
            lp.add_constraint(t+s >= 2)
            lp.add_constraint(t-y <= 1)
            lp.set_objective(x+y)
            backend = lp.get_backend()
            names = {key: backend.col_name(next(iter(lp[key].dict())))
                     for key in ('x', 'y')}
            auxiliary_names = {backend.col_name(next(iter(variable.dict()))): bounds
                               for variable, bounds in ((s, (0, 5)), (t, (-1, 2)))}
            program = LazyBinaryProgram(lp, self.separator,
                                        use_callback=callback)
            self.assertEqual({key: variable.name for key, variable in
                              program.variables.items()}, names)
            self.assertTrue(program.feasible())
            self.assertEqual(len(program.cut_pool), 1)
            for bits in itertools.product((0, 1), repeat=2):
                expected = sum(bits) == 1
                for key, bit in zip(('x', 'y'), bits):
                    program.set_min(key, bit)
                    program.set_max(key, bit)
                    self.assertEqual((program.get_min(key), program.get_max(key)),
                                     (bit, bit))
                self.assertEqual(program.feasible(), expected, (callback, bits))
                clone = program.clone()
                self.assertEqual(clone.feasible(), expected, (callback, bits))
                if expected:
                    expected_values = dict(zip(('x', 'y'), bits))
                    self.assertEqual(dict(program.extend()), expected_values)
                    self.assertEqual(dict(clone.extend()), expected_values)
                auxiliaries = {v.name: v for v in program.model.getVars(False)
                               if v.name in auxiliary_names}
                for name, bounds in auxiliary_names.items():
                    variable = auxiliaries[name]
                    self.assertEqual((variable.getLbOriginal(), variable.getUbOriginal()),
                                     bounds)
                # Temporary bounds belong to the native copy, not the input.
                for key in ('x', 'y'):
                    self.assertEqual((lp.get_min(lp[key]), lp.get_max(lp[key])),
                                     (0, 1))

    def test_ambiguous_pivot_names_are_rejected(self):
        lp = self.model()
        backend = lp.get_backend()
        backend.add_variable(integer=True, name=backend.col_name(0))
        with self.assertRaisesRegex(ValueError, 'unique nonempty SCIP names'):
            LazyBinaryProgram(lp, self.separator, use_callback=False)

    def test_learned_cuts_survive_transform_reset_and_clone(self):
        for callback in (True, False):
            program = LazyBinaryProgram(self.model(), self.separator,
                                        use_callback=callback)
            self.assertTrue(program.feasible())
            self.assertEqual(len(program.cut_pool), 1)
            program.set_min('x', 1)
            program.set_min('y', 1)
            self.assertEqual(len(program._installed), 1)
            self.assertFalse(program.feasible())
            program.set_min('y', 0)
            self.assertEqual(dict(program.extend()), {'x': 1, 'y': 0})
            clone = program.clone()
            self.assertIsNot(clone.model, program.model)
            self.assertEqual(dict(clone.extend()), {'x': 1, 'y': 0})
            self.assertEqual(len(clone.cut_pool), 1)

    def test_checked_witness_is_reused_until_bounds_or_pool_change(self):
        for callback in (True, False):
            program = LazyBinaryProgram(self.model(), lambda values: [],
                                        use_callback=callback)
            self.assertTrue(program.feasible())
            solves = program.statistics['solves']
            self.assertTrue(program.feasible())
            self.assertIsNotNone(program.extend())
            self.assertEqual(program.statistics['solves'], solves)
            # A shared clone can discover a new global cut. It must invalidate
            # a cached witness if that witness violates the newly grown pool.
            spec, coefficients, rhs = program._normalize({'x': 1, 'y': 1}, 0)
            program.cut_pool[spec] = coefficients, rhs
            self.assertFalse(program.feasible())
            self.assertGreater(program.statistics['solves'], solves)

    def test_callback_and_oracle_errors_propagate(self):
        def broken(values):
            raise ValueError('oracle failed')
        failures = [(broken, ValueError),
                    (lambda values: [({'x': 0.5}, 0)], ValueError),
                    (lambda values: [({'unknown': 1}, 0)], KeyError),
                    (lambda values: [({'x': 1}, 2)], ValueError)]
        for callback in (True, False):
            for separator, error in failures:
                with self.subTest(callback=callback, error=error):
                    program = LazyBinaryProgram(self.model(), separator,
                                                use_callback=callback)
                    with self.assertRaises(error):
                        program.feasible()

    def test_resource_limit_is_not_reported_as_infeasible(self):
        for callback in (True, False):
            program = LazyBinaryProgram(self.model(), self.separator,
                                        use_callback=callback)
            program.model.setRealParam('limits/time', 0)
            with self.assertRaisesRegex(RuntimeError, 'timelimit'):
                program.feasible()

    def test_native_handler_does_not_retain_dead_programs(self):
        for callback in (True, False):
            program = LazyBinaryProgram(self.model(), self.separator,
                                        use_callback=callback)
            self.assertTrue(program.feasible())
            reference = weakref.ref(program)
            del program
            gc.collect()
            self.assertIsNone(reference())

    def test_weighted_bit_cuts_match_integer_dot_products(self):
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        keys = tuple(range(7))
        lp.add_constraint(lp.sum(lp[key] for key in keys) >= 0)
        program = LazyBinaryProgram(lp, lambda values: [])
        for j in range(20):
            coefficients = {key: ((key+1)*(j+2)) % 7-3 for key in keys}
            rhs = j % 7-3
            spec, coefficients, rhs = program._normalize(coefficients, rhs)
            program.cut_pool[spec] = coefficients, rhs
        for bits in range(1 << len(keys)):
            values = {key: (bits >> i) & 1 for i, key in enumerate(keys)}
            violated = {spec for spec, (coefficients, rhs) in program.cut_pool.items()
                        if sum(value*values[key] for key, value in coefficients.items()) > rhs}
            actual = program._known_violation(bits)
            if violated:
                self.assertIn(actual, violated)
            else:
                self.assertIsNone(actual)

    def test_new_cut_suffix_is_checked_for_cached_candidates(self):
        program = LazyBinaryProgram(self.model(), lambda values: [])
        # No cut initially excludes the all-one assignment.
        bits = (1 << len(program.variables))-1
        self.assertFalse(program._violations(bits))
        spec, coefficients, rhs = program._normalize({'x': 2, 'y': 2}, 2)
        program.cut_pool[spec] = coefficients, rhs
        self.assertEqual(program._violations(bits), [spec])


if __name__ == '__main__':
    unittest.main(verbosity=2)

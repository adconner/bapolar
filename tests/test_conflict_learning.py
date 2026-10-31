"""Learned no-goods must remain valid after probes, relaxation, and cloning."""
import itertools
from pathlib import Path
import random
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import MixedIntegerLinearProgram

from scip_incremental import SCIPBinaryProgram
from scip_lazy import LazyBinaryProgram


class ConflictLearningTests(unittest.TestCase):
    def adapters(self, lp, policy='probe', **options):
        yield 'eager', SCIPBinaryProgram(lp, conflict_policy=policy, **options)
        for callback in (False, True):
            yield ('callback' if callback else 'resolve'), LazyBinaryProgram(
                lp, lambda values: [], use_callback=callback,
                conflict_policy=policy, **options)

    def implication_model(self, initial_zero=False):
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        integer = lp.new_variable(integer=True, nonnegative=False)
        real = lp.new_variable(real=True, nonnegative=False)
        a, q, b, u, c = lp['a'], integer['Q'], lp['b'], real['U'], lp['c']
        lp.set_min(q, 0)
        lp.set_max(q, 3)
        lp.set_min(u, 0)
        lp.set_max(u, 1)
        lp.add_constraint(a <= b)
        lp.add_constraint(q == 2*a+b)
        lp.add_constraint(2*u == c)
        if initial_zero:
            lp.set_max(b, 0)
        return lp

    def bounds(self, program):
        return {key: (program.get_min(key), program.get_max(key))
                for key in program.variables}

    def fix(self, program, keys, lower, upper):
        for key, lo, hi in zip(keys, lower, upper):
            program.set_min(key, lo)
            program.set_max(key, hi)

    def assert_valid_nogoods(self, program, points):
        # The oracle is independent of SCIP and of its chosen deletion order.
        # Each point is a complete Boolean assignment with an actual auxiliary
        # lifting. No learned clause may exclude any such point.
        for point in points:
            bits = sum(point[key] << i for i, key in enumerate(program._keys))
            for ones, zeros in program._nogood_pool:
                self.assertFalse(bits & ones == ones and bits & zeros == 0,
                                 (point, ones, zeros))

    def test_policy_controls_learning_and_probe_never_leaves_positive_bounds(self):
        points = [dict(zip(('a', 'b', 'c'), p))
                  for p in itertools.product((0, 1), repeat=3) if p[0] <= p[1]]
        for policy in ('none', 'cache', 'probe', 'minimize'):
            for name, program in self.adapters(self.implication_model(), policy,
                                               conflict_budget=8):
                with self.subTest(policy=policy, adapter=name):
                    program.set_max('b', 0)
                    program.set_min('c', 1)
                    before = self.bounds(program)
                    self.assertFalse(program.probe_ones(('a',)))
                    self.assertEqual(self.bounds(program), before)
                    self.assertEqual(bool(program._nogood_pool),
                                     policy in ('probe', 'minimize'))
                    self.assert_valid_nogoods(program, points)
                    program.set_max('b', 1)
                    self.assertTrue(program.probe_ones(('a',)))
                    # A solver's forced one is not an explicit polynomial row.
                    self.assertEqual(program.get_min('a'), 0)
                    self.assertEqual(program.get_max('a'), 1)

    def test_initial_negative_bounds_and_all_later_relaxations_match_exact_liftings(self):
        keys = ('a', 'b', 'c')
        points = [p for p in itertools.product((0, 1), repeat=3) if p[0] <= p[1]]
        point_dicts = [dict(zip(keys, p)) for p in points]
        states = list(itertools.product((0, 1), repeat=6))
        random.Random(6221).shuffle(states)
        for policy in ('probe', 'minimize'):
            for name, program in self.adapters(self.implication_model(True), policy,
                                               conflict_budget=8, cache_size=2):
                program.set_min('c', 1)
                self.assertFalse(program.probe_ones(('a',)))
                # b=0 was an INITIAL native bound, not a bound set by the DFS.
                # Its later relaxation must make a=b=1 possible again.
                program.set_max('b', 1)
                self.assertTrue(program.probe_ones(('a', 'b')))
                for index, state in enumerate(states):
                    lo, hi = state[:3], state[3:]
                    self.fix(program, keys, lo, hi)
                    admissible = [p for p in points if all(
                        a <= value <= b for a, value, b in zip(lo, p, hi))]
                    with self.subTest(policy=policy, adapter=name, state=state):
                        self.assertEqual(program.feasible(), bool(admissible))
                        before = self.bounds(program)
                        probe = ('a',) if index % 2 else ('a', 'c')
                        expected = [p for p in admissible
                                    if all(p[keys.index(key)] for key in probe)]
                        self.assertEqual(program.probe_ones(probe), bool(expected))
                        self.assertEqual(self.bounds(program), before)
                        if admissible:
                            answer = dict(program.extend())
                            self.assertIn(tuple(answer[k] for k in keys), admissible)
                self.assert_valid_nogoods(program, point_dicts)

    def test_empty_unsat_explanation_differs_from_contradictory_temporary_bounds(self):
        for policy in ('probe', 'minimize'):
            lp = MixedIntegerLinearProgram(solver='SCIP')
            lp.set_binary(lp.default_variable())
            lp.add_constraint(lp['x'] >= 0)
            for name, program in self.adapters(lp, policy):
                with self.subTest(policy=policy, adapter=name, case='contradiction'):
                    program.set_min('x', 1)
                    program.set_max('x', 0)
                    before = self.bounds(program)
                    self.assertFalse(program.probe_ones(()))
                    self.assertEqual(self.bounds(program), before)
                    self.assertNotIn((0, 0), program._nogood_pool)
                    self.assert_valid_nogoods(program, ({'x': 0}, {'x': 1}))
                    program.set_min('x', 0)
                    program.set_max('x', 1)
                    self.assertTrue(program.feasible())
            impossible = MixedIntegerLinearProgram(solver='SCIP')
            impossible.set_binary(impossible.default_variable())
            impossible.add_constraint(impossible['x'] == 0)
            impossible.add_constraint(impossible['x'] == 1)
            for name, program in self.adapters(impossible, policy):
                with self.subTest(policy=policy, adapter=name, case='empty core'):
                    self.assertFalse(program.probe_ones(()))
                    self.assertIn((0, 0), program._nogood_pool)
                    program.set_min('x', 1)
                    self.assertFalse(program.feasible())

    def test_undecided_outer_probe_restores_bounds_and_learns_nothing(self):
        for policy in ('probe', 'minimize'):
            for name, program in self.adapters(self.implication_model(True), policy):
                with self.subTest(policy=policy, adapter=name):
                    program.set_min('c', 1)
                    before = self.bounds(program)
                    program.model.setRealParam('limits/time', 0)
                    with self.assertRaisesRegex(RuntimeError, 'timelimit'):
                        program.probe_ones(('a',))
                    self.assertEqual(self.bounds(program), before)
                    self.assertFalse(program._nogood_pool)
                    program.model.setRealParam('limits/time', 1e20)
                    self.assertTrue(program.feasible())

    def test_callback_and_resolve_errors_restore_probe_bounds(self):
        def broken(values):
            raise ValueError('probe oracle failed')
        for callback in (False, True):
            program = LazyBinaryProgram(self.implication_model(), broken,
                use_callback=callback, conflict_policy='minimize')
            program.set_max('c', 0)
            before = self.bounds(program)
            with self.assertRaisesRegex(ValueError, 'probe oracle failed'):
                program.probe_ones(('a',))
            self.assertEqual(self.bounds(program), before)
            self.assertFalse(program._nogood_pool)

    def test_minimizer_failure_restores_all_bounds_and_preserves_only_valid_clauses(self):
        points = [dict(zip(('a', 'b', 'c'), p))
                  for p in itertools.product((0, 1), repeat=3) if p[0] <= p[1]]
        for name, program in self.adapters(self.implication_model(True), 'minimize',
                                           conflict_budget=8):
            program.set_min('c', 1)
            before = self.bounds(program)
            native = program.model

            class FailedSecondSolve:
                calls = 0

                def __getattr__(self, key):
                    return getattr(native, key)

                def optimize(self):
                    self.calls += 1
                    if self.calls == 2:
                        raise ValueError('minimization failed')
                    return native.optimize()

            proxy = FailedSecondSolve()
            program.model = proxy
            with self.subTest(adapter=name):
                with self.assertRaisesRegex(ValueError, 'minimization failed'):
                    program.probe_ones(('a',))
                self.assertEqual(proxy.calls, 2)
                self.assertEqual(self.bounds(program), before)
                self.assert_valid_nogoods(program, points)
                program.model = native
                # This needs the restored virtual bounds to be synchronized;
                # a trial fixing must not leak into the next actual query.
                self.assertTrue(program.feasible())

    def test_lazy_clones_share_nogoods_and_geometric_cuts_without_changing_solutions(self):
        keys = ('a', 'b', 'c', 'd')
        def geometric(values):
            return [({'c': 1, 'd': 1}, 1)] if values['c']+values['d'] > 1 else []
        points = [p for p in itertools.product((0, 1), repeat=4)
                  if p[0] <= p[1] and p[2]+p[3] <= 1]
        for callback in (False, True):
            for policy in ('probe', 'minimize'):
                lp = MixedIntegerLinearProgram(solver='SCIP')
                lp.set_binary(lp.default_variable())
                lp.add_constraint(lp['a'] <= lp['b'])
                lp.add_constraint(lp['c']+lp['d'] >= 0)
                program = LazyBinaryProgram(lp, geometric, use_callback=callback,
                    conflict_policy=policy, conflict_budget=8)
                clone = program.clone()
                self.assertIs(program._nogood_pool, clone._nogood_pool)
                self.assertIs(program.cut_pool, clone.cut_pool)
                program.set_max('b', 0)
                self.assertFalse(program.probe_ones(('a',)))
                self.assertTrue(clone._nogood_pool)
                program.set_max('b', 1)
                self.assertFalse(clone.probe_ones(('c', 'd')))
                self.assertTrue(program.cut_pool)
                for current in (program, clone):
                    self.assert_valid_nogoods(current, [dict(zip(keys, p)) for p in points])
                    for point in itertools.product((0, 1), repeat=4):
                        self.fix(current, keys, point, point)
                        with self.subTest(callback=callback, policy=policy,
                                          point=point, clone=current is clone):
                            self.assertEqual(current.feasible(), point in points)

    def test_learning_without_answer_reuse_installs_native_rows_including_empty_clause(self):
        for policy in ('probe', 'minimize'):
            for name, program in self.adapters(self.implication_model(True), policy,
                                               reuse=False, conflict_budget=8):
                with self.subTest(policy=policy, adapter=name, case='mixed clause'):
                    program.set_min('c', 1)
                    self.assertFalse(program.probe_ones(('a',)))
                    self.assertTrue(program._nogood_pool)
                    program.set_min('c', 0)
                    program.set_max('b', 1)
                    program.set_min('a', 1)
                    program.set_min('b', 1)
                    self.assertTrue(program.feasible())
                    self.assertGreater(program.statistics.get('nogoods_installed', 0), 0)
                    self.assertEqual(dict(program.extend())['a'], 1)
                    # After a second arbitrary relaxation/tightening, native
                    # cuts still express the original implication correctly.
                    program.set_min('b', 0)
                    program.set_max('b', 0)
                    self.assertFalse(program.feasible())

            lp = MixedIntegerLinearProgram(solver='SCIP')
            lp.set_binary(lp.default_variable())
            lp.add_constraint(lp['x'] == 0)
            lp.add_constraint(lp['x'] == 1)
            for name, program in self.adapters(lp, policy, reuse=False):
                with self.subTest(policy=policy, adapter=name, case='native empty clause'):
                    self.assertFalse(program.probe_ones(()))
                    self.assertIn((0, 0), program._nogood_pool)
                    # With answer reuse disabled this must really install
                    # 0 <= -1 in SCIP, rather than stop at a cached conflict.
                    solves = program.statistics['solves']
                    self.assertFalse(program.feasible())
                    self.assertGreater(program.statistics['solves'], solves)
                    self.assertGreater(program.statistics.get('nogoods_installed', 0), 0)

    def test_minimized_conflict_is_reused_under_an_opposite_irrelevant_prefix(self):
        for name, program in self.adapters(self.implication_model(True), 'minimize',
                                           conflict_budget=8):
            with self.subTest(adapter=name):
                program.set_min('c', 1)
                self.assertFalse(program.probe_ones(('a',)))
                self.assertGreater(program.statistics.get('minimization_literals_removed', 0), 0)
                self.assertLessEqual(program.statistics['minimization_checks'], 8)
                # c is irrelevant to a<=b. Its opposite fixing invalidates
                # the original full explanation but not the smaller one.
                program.set_min('c', 0)
                program.set_max('c', 0)
                self.assertFalse(program.probe_ones(('a',)))
                self.assertGreater(program.statistics.get('nogood_cross_branch_hits', 0), 0)
                program.set_max('b', 1)
                self.assertTrue(program.probe_ones(('a',)))
                self.assertEqual((program.get_min('a'), program.get_max('a')), (0, 1))

    def test_row_limit_retains_long_conflicts_after_cache_eviction_and_through_clones(self):
        keys = ('a', 'b', 'c', 'd')
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        lp.add_constraint(lp['a'] <= lp['b'])
        lp.add_constraint(lp['c'] <= lp['d'])
        points = [p for p in itertools.product((0, 1), repeat=4)
                  if p[0] <= p[1] and p[2] <= p[3]]
        for name, program in self.adapters(lp, 'probe', conflict_row_limit=1, cache_size=1):
            with self.subTest(adapter=name):
                program.set_max('b', 0)
                self.assertFalse(program.probe_ones(('a',)))
                self.assertEqual(len(program._nogood_pool), 1)
                core = next(iter(program._nogood_pool))
                self.assertEqual((core[0] | core[1]).bit_count(), 2)

                # An independent native contradiction evicts the ordinary
                # one-entry conflict cache and processes the long no-good.
                program.set_max('b', 1)
                program.set_min('c', 1)
                program.set_max('d', 0)
                self.assertFalse(program.feasible())
                self.assertNotIn(core, program._conflicts)
                self.assertEqual(program.statistics.get('nogoods_installed', 0), 0)
                self.assertGreater(program.statistics.get('nogood_rows_skipped', 0), 0)
                self.assertEqual(program._processed_nogood_count, len(program._nogood_pool))

                program.set_min('c', 0)
                program.set_max('d', 1)
                program.set_max('b', 0)
                solves = program.statistics['solves']
                hits = program.statistics.get('nogood_hits', 0)
                self.assertFalse(program.probe_ones(('a',)))
                self.assertEqual(program.statistics['solves'], solves)
                self.assertGreater(program.statistics.get('nogood_hits', 0), hits)
                self.assertEqual(len(program._nogood_pool), 1)

                for point in itertools.product((0, 1), repeat=4):
                    self.fix(program, keys, point, point)
                    self.assertEqual(program.feasible(), point in points)
                self.assertEqual(program.statistics.get('nogoods_installed', 0), 0)
                self.assertIn(core, program._nogood_pool)

                self.fix(program, keys, (0,)*4, (1,)*4)
                self.assertTrue(program.feasible())
                if isinstance(program, LazyBinaryProgram):
                    clone = program.clone()
                    self.assertEqual(clone.conflict_row_limit, 1)
                    self.assertIs(clone._nogood_pool, program._nogood_pool)
                    self.assertTrue(clone.feasible())
                    self.assertEqual(clone._processed_nogood_count, len(clone._nogood_pool))
                    self.assertEqual(clone.statistics.get('nogoods_installed', 0), 0)
                    skipped = clone.statistics.get('nogood_rows_skipped', 0)
                    solves = clone.statistics['solves']
                    self.assertTrue(clone.feasible())
                    self.assertEqual(clone.statistics['solves'], solves)
                    self.assertEqual(clone.statistics.get('nogood_rows_skipped', 0), skipped)
                    clone.set_max('b', 0)
                    self.assertFalse(clone.probe_ones(('a',)))
                    self.assertIn(core, clone._nogood_pool)


if __name__ == '__main__':
    unittest.main()

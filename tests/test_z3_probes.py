"""Exact learned probe clauses must survive arbitrary pivot backtracking."""
import itertools
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import MixedIntegerLinearProgram
import z3
from z3_backend import Z3BinaryProgram


class Z3ProbeTests(unittest.TestCase):
    def model(self):
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        lp['x'], lp['y']
        return lp

    def check_all_bounds(self, program, predicate):
        keys = tuple(program.variables)
        points = [bits for bits in itertools.product((0, 1), repeat=len(keys))
                  if predicate(dict(zip(keys, bits)))]
        for bounds in itertools.product(((0, 1), (0, 0), (1, 1)), repeat=len(keys)):
            for key in keys:
                if program.get_min(key):
                    program.set_min(key, 0)
                if not program.get_max(key):
                    program.set_max(key, 1)
            for key, (lo, hi) in zip(keys, bounds):
                if lo:
                    program.set_min(key, 1)
                if not hi:
                    program.set_max(key, 0)
            expected = any(all(lo <= value <= hi for value, (lo, hi)
                               in zip(point, bounds)) for point in points)
            self.assertEqual(program.feasible(), expected, bounds)

    def test_initial_prefix_is_included_and_duplicate_probes_learn_once(self):
        lp = self.model()
        lp.add_constraint(lp['x']+lp['y'] <= 1)
        lp.set_min(lp['x'], 1)  # A context fixing present at construction.
        program = Z3BinaryProgram(lp)
        assertions = len(program.solver.assertions())
        for _ in range(2):
            self.assertFalse(program.probe_ones(['y', 'y']))
            self.assertEqual(program.lower, {'x': 1, 'y': 0})
        self.assertEqual(program.statistics, dict(probe_calls=2, probe_unsat=2,
                         nogoods_learned=1, nogood_literals=2))
        self.assertEqual(len(program.solver.assertions()), assertions+1)
        # Learning only y=0 would wrongly reject this sibling branch.
        program.set_min('x', 0)
        program.set_min('y', 1)
        self.assertTrue(program.feasible())
        self.check_all_bounds(program, lambda values: sum(values.values()) <= 1)

    def test_negative_context_literals_and_feasible_probe_restore_bounds(self):
        lp = self.model()
        lp.add_constraint(lp['x'] <= lp['y'])
        program = Z3BinaryProgram(lp)
        program.set_max('y', 0)
        self.assertFalse(program.probe_ones(['x']))
        self.assertEqual(program.lower, {'x': 0, 'y': 0})
        self.assertEqual(program.upper, {'x': 1, 'y': 0})
        self.assertEqual(program.statistics['nogood_literals'], 2)
        self.assertFalse(program.probe_ones(['x']))
        self.assertEqual(program.statistics['nogoods_learned'], 1)
        program.set_max('y', 1)
        self.assertTrue(program.probe_ones(['x']))
        self.assertEqual(program.lower, {'x': 0, 'y': 0})
        self.check_all_bounds(program, lambda values: values['x'] <= values['y'])

    def test_integer_auxiliary_reason_is_retained_in_a_boolean_core(self):
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        dimensions = lp.new_variable(integer=True, nonnegative=True)
        x, dimension, y = lp['x'], dimensions['S'], lp['y']
        lp.set_max(dimension, 1)
        lp.add_constraint(dimension == x+y)
        program = Z3BinaryProgram(lp)
        self.assertFalse(program.probe_ones(['x', 'y']))
        self.assertEqual(program.lower, {'x': 0, 'y': 0})
        self.assertEqual(program.statistics['nogoods_learned'], 1)
        self.check_all_bounds(program, lambda values: sum(values.values()) <= 1)

    def test_all_keys_are_validated_before_any_mutation(self):
        program = Z3BinaryProgram(self.model())
        previous = dict(program.lower)
        with self.assertRaises(KeyError):
            program.probe_ones(['x', 'missing'])
        self.assertEqual(program.lower, previous)
        self.assertEqual(program.statistics['probe_calls'], 0)
        self.assertEqual(program.statistics['nogoods_learned'], 0)

    def test_unknown_and_exceptions_restore_bounds_without_learning(self):
        for error in ('unknown', 'check', 'add'):
            with self.subTest(error=error):
                lp = self.model()
                lp.add_constraint(lp['x']+lp['y'] <= 1)
                program = Z3BinaryProgram(lp)
                if error == 'unknown':
                    patches = (patch.object(program.solver, 'check', return_value=z3.unknown),
                               patch.object(program.solver, 'reason_unknown', return_value='test limit'))
                elif error == 'check':
                    patches = (patch.object(program.solver, 'check',
                                            side_effect=RuntimeError('test failure')),)
                else:
                    patches = (patch.object(program.solver, 'add',
                                            side_effect=RuntimeError('test failure')),)
                from contextlib import ExitStack
                with ExitStack() as stack:
                    for mock in patches:
                        stack.enter_context(mock)
                    with self.assertRaises(RuntimeError):
                        program.probe_ones(['x', 'y'])
                self.assertEqual(program.lower, {'x': 0, 'y': 0})
                self.assertEqual(program.statistics['nogoods_learned'], 0)
                self.assertEqual(len(program._nogoods), 0)
                self.assertTrue(program.feasible())

    def test_contradictory_probe_skips_a_tautological_clause(self):
        program = Z3BinaryProgram(self.model())
        program.set_max('x', 0)
        assertions = len(program.solver.assertions())
        self.assertFalse(program.probe_ones(['x']))
        self.assertEqual(program.lower['x'], 0)
        self.assertEqual(program.upper['x'], 0)
        self.assertEqual(program.statistics['probe_unsat'], 1)
        self.assertEqual(program.statistics['nogoods_learned'], 0)
        self.assertEqual(len(program.solver.assertions()), assertions)
        self.assertTrue(program.feasible())

    def test_empty_core_learns_global_infeasibility_once(self):
        lp = self.model()
        lp.add_constraint(lp['x'] == 0)
        lp.add_constraint(lp['x'] == 1)
        program = Z3BinaryProgram(lp)
        assertions = len(program.solver.assertions())
        self.assertFalse(program.probe_ones([]))
        self.assertFalse(program.probe_ones([]))
        self.assertEqual(program.statistics['nogoods_learned'], 1)
        self.assertEqual(program.statistics['nogood_literals'], 0)
        self.assertEqual(len(program.solver.assertions()), assertions+1)


if __name__ == '__main__':
    unittest.main(verbosity=2)

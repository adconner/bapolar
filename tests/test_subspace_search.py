"""Intrinsic dimension variables must preserve every independently checked fiber."""
import contextlib
import io
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from audit.exact import ExactBinaryProgram
from audit.benchmark_lazy_cuts import search_with_strategy
from test_foundation_enumeration import FiniteWeakReference
import test_foundation_enumeration as foundation


class SubspaceSearchTests(unittest.TestCase):
    def cases(self):
        fixtures = foundation.FoundationEnumerationTests()
        bilinear = fixtures.bilinear_problem()
        a, b, c, d = bilinear.R0.gens()
        raising = fixtures.raising_problem(2)
        u, v, w = raising.R0.gens()
        coupled = fixtures.raising_problem(1)
        x, y, z = coupled.R0.gens()
        return [
            (bilinear, 2, ((1, 1),), ((2, 1), (1, 2)), []),
            (bilinear, 2, ((1, 1),), ((2, 1), (1, 2)), [a*d+b*c]),
            (raising, 3, ((2,),), ((3,),), []),
            (raising, 3, ((2,),), ((3,),), [u*u, u*v+u*w]),
            (coupled, 2, ((1,), (2,)), ((3,),), []),
            (coupled, 2, ((1,), (2,)), ((3,),), [x, y*y+y*z]),
        ]

    def check_cases(self, strategies):
        for index, (problem, rank, searched, checks, core) in enumerate(self.cases()):
            oracle = FiniteWeakReference(problem, rank, searched, checks, core)
            expected = oracle.enumerate()
            K = problem.R0.ideal(core)
            mod = None if K.is_zero() else foundation.code.JDat(problem, K)
            for strategy in strategies:
                with self.subTest(case=index, strategy=strategy):
                    with contextlib.redirect_stdout(io.StringIO()):
                        families = list(search_with_strategy(
                            problem,rank,searched,checks,strategy,J=K,mod=mod,
                            subspace_budget=8))
                    actual, zero_fibers = oracle.specialize_search(families)
                    self.assertEqual(actual, expected)
                    if any(problem.num_params(J) for J in families):
                        self.assertGreater(zero_fibers, 0)

    def test_all_four_scip_strategies_preserve_every_parameter_fiber(self):
        self.check_cases(('eager', 'lazy', 'hybrid', 'resolve'))

    def test_exact_integer_audit_preserves_every_parameter_fiber(self):
        with patch.dict(foundation.namespace, BinaryProgram=ExactBinaryProgram):
            self.check_cases(('eager',))


if __name__ == '__main__':
    unittest.main()

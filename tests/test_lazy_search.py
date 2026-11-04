"""On-demand cuts must preserve the independently enumerated weak solutions."""
import contextlib
import io
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from audit.support import load_code
from audit.benchmark_lazy_cuts import search_with_strategy
from test_foundation_enumeration import FiniteWeakReference
import test_foundation_enumeration as foundation

code, _ = load_code()


class LazySearchTests(unittest.TestCase):
    def test_callback_and_resolve_match_exhaustive_parameter_fibers(self):
        fixtures = foundation.FoundationEnumerationTests()
        bilinear = fixtures.bilinear_problem()
        a, b, c, d = bilinear.R0.gens()
        raising = fixtures.raising_problem(2)
        u, v, w = raising.R0.gens()
        coupled = fixtures.raising_problem(1)
        x, y, z = coupled.R0.gens()
        cases = [
            (bilinear, 2, ((1, 1),), ((2, 1), (1, 2)), []),
            (bilinear, 2, ((1, 1),), ((2, 1), (1, 2)), [a*d+b*c]),
            (raising, 3, ((2,),), ((3,),), []),
            (raising, 3, ((2,),), ((3,),), [u*u, u*v+u*w]),
            (coupled, 2, ((1,), (2,)), ((3,),), []),
            (coupled, 2, ((1,), (2,)), ((3,),), [x, y*y+y*z]),
        ]
        for index, (problem, rank, searched, checks, core) in enumerate(cases):
            oracle = FiniteWeakReference(problem, rank, searched, checks, core)
            expected = oracle.enumerate()
            K = problem.R0.ideal(core)
            mod = None if K.is_zero() else code.JDat(problem, K)
            for strategy in ('lazy', 'hybrid', 'resolve'):
                with self.subTest(case=index, strategy=strategy):
                    with contextlib.redirect_stdout(io.StringIO()):
                        families = list(search_with_strategy(
                            problem,rank,searched,checks,strategy,J=K,mod=mod))
                    actual, zero_fibers = oracle.specialize_search(families)
                    self.assertEqual(actual, expected)
                    if any(problem.num_params(J) for J in families):
                        self.assertGreater(zero_fibers, 0)

    def test_zero_node_budget_preserves_the_algebraic_search(self):
        fixtures = foundation.FoundationEnumerationTests()
        problem = fixtures.bilinear_problem()
        searched, checks = ((1, 1),), ((2, 1), (1, 2))
        oracle = FiniteWeakReference(problem, 2, searched, checks, [])
        with contextlib.redirect_stdout(io.StringIO()):
            families = list(problem.get_ideals_for_tm(
                2, searched, checks, backend='scip_lazy', cut_node_limit=0))
        actual, _ = oracle.specialize_search(families)
        self.assertEqual(actual, oracle.enumerate())


if __name__ == '__main__':
    unittest.main()

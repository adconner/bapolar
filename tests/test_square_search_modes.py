"""Square bounds and frozen products must survive SCIP strategies and Z3."""
import contextlib
import io
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import QQ, matrix
from audit.support import load_code

code, namespace = load_code()


class SquareSearchModesTests(unittest.TestCase):
    def test_unchanged_validated_core_reuses_square_without_reclosure(self):
        xs, ys = code.get_defining_variables(QQ, (2, 2))
        problem = code.BorderApolarity((xs[0]*ys[0], (2, 2), matrix(QQ, 0, 4), []))
        a, b, c, d = problem.R0.gens()
        frozen = code.JDat(problem, problem.R0.ideal(b, d))
        original, calls = namespace['square'], []
        def counted(*args, **kwargs):
            calls.append(1)
            return original(*args, **kwargs)
        with patch.dict(namespace, square=counted), patch.object(
                problem, 'borel_closure', side_effect=AssertionError('validated core was reclosed')):
            for backend in ('scip', 'z3'):
                with contextlib.redirect_stdout(io.StringIO()):
                    candidates = list(problem.get_ideals_for_tm(
                        1, (), mod=frozen, square_tests=((2, 2),), backend=backend))
                self.assertEqual(len(candidates), 1)
        self.assertEqual(len(calls), 1)

    def test_nonmonomial_core_preserves_exact_parameter_zero_fiber(self):
        xs, ys = code.get_defining_variables(QQ, (2, 2))
        problem = code.BorderApolarity((xs[0]*ys[0]+xs[1]*ys[1],
                                       (2, 2), matrix(QQ, 0, 4), []))
        a, b, c, d = problem.R0.gens()
        frozen = code.JDat(problem, problem.R0.ideal(a*a-b*b, c*c-d*d))
        R = problem.get_ring(1)
        a, b, c, d, t = R.gens()
        initial = R.ideal(a*a-b*b, c*c-d*d,
                          a*c-b*d+t*(a*d+b*c), a*d-b*c)
        for mod in (problem.zero, frozen):
            for backend, strategy in [('scip', s) for s in ('eager', 'lazy', 'hybrid', 'resolve')]+[('z3', 'eager')]:
                with self.subTest(frozen=not mod.J.is_zero(), strategy=strategy, backend=backend):
                    with contextlib.redirect_stdout(io.StringIO()):
                        candidates = list(problem.get_ideals_for_tm(
                            2, ((1, 1),), ((2, 1), (1, 2)),
                            Jxi=(initial, 1), mod=mod,
                            square_tests=((2, 2),), simplify_existing=False,
                            cut_strategy=strategy, backend=backend))
                    self.assertEqual(len(candidates), 1)
                    equations, _ = problem.get_param_ideal(*candidates[0])
                    self.assertEqual(equations.radical(),
                                     equations.ring().ideal(equations.ring().gen()))

    def test_frozen_square_rejection_with_no_ordinary_arrow(self):
        xs, ys = code.get_defining_variables(QQ, (2, 2))
        problem = code.BorderApolarity((xs[0]*ys[0], (2, 2), matrix(QQ, 0, 4), []))
        a, b, c, d = problem.R0.gens()
        initial = problem.R0.ideal(b, d)
        frozen = code.JDat(problem, initial)
        for backend, strategy in [('scip', s) for s in ('eager', 'lazy', 'hybrid', 'resolve')]+[('z3', 'eager')]:
            for rank, expected in ((1, 1), (2, 0)):
                with self.subTest(strategy=strategy, rank=rank, backend=backend):
                    with contextlib.redirect_stdout(io.StringIO()):
                        candidates = list(problem.get_ideals_for_tm(
                            rank, (), mod=frozen,
                            square_tests=((2, 2),), cut_strategy=strategy, backend=backend))
                    self.assertEqual(len(candidates), expected)


if __name__ == '__main__':
    unittest.main()

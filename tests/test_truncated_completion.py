"""Completion checks must certify the ideal beyond the bounded search degree."""
import contextlib
import io
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import *
from audit.support import load_code

code, namespace = load_code()


class TruncatedCompletionTests(unittest.TestCase):
    def setUp(self):
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()
        xs, ys = code.get_defining_variables(QQ, (2, 2))
        self.problem = code.BorderApolarity((xs[0]*ys[0], (2, 2),
                                             matrix(ZZ, 0, 4), []))

    def tearDown(self):
        self.output.__exit__(None, None, None)

    def test_missing_cubic_relation_prevents_quadratic_completion(self):
        problem = self.problem
        a, b, c, d = problem.R0.gens()
        J = problem.R0.ideal([a*b, a*d, b*c+b*d, c*d+2*d*d])
        code.JDat(problem, J)  # The counterexample satisfies the input contract.
        _, lower, upper = problem.codimension_bounds(J, 2)
        for leading in (lower, upper):
            self.assertEqual(leading.hilbert_series(), problem.target_hilbert_series_td(2))
            self.assertEqual(problem.multigraded_hilbert_series(leading),
                             problem.target_hilbert_series(2))
        # The S-polynomial b*(c*d+2*d^2)-d*(b*c+b*d) is b*d^2.
        self.assertEqual(sum(J.reduce(m) == m for m in problem.all_monomials((1, 2))), 1)
        schedule = [[(2, 0), (1, 1), (0, 2)]]
        self.assertEqual(list(code.search_by_sequence(
            problem, 2, schedule, J=J, mode='together')), [])

    def test_genuine_two_point_ideal_still_completes(self):
        problem = self.problem
        a, b, c, d = problem.R0.gens()
        J = problem.R0.ideal([a*b, a*d, b*c, c*d])
        result = list(code.search_by_sequence(
            problem, 2, [[(2, 0), (1, 1), (0, 2)]], J=J, mode='together'))
        self.assertEqual(len(result), 1)
        ideal = result[0]
        self.assertEqual(problem.num_params(ideal), 0)
        self.assertEqual(ideal, J)
        for tm in ((1, 2), (2, 1), (3, 3)):
            self.assertEqual(sum(ideal.reduce(m) == m for m in problem.all_monomials(tm)), 2)

    def test_completion_preserves_parameter_family_and_zero_fiber(self):
        problem = self.problem
        R = problem.get_ring(1)
        a, b, c, d, t = R.gens()
        J = R.ideal([a*b, a*d, b*c+t*b*d, c*d+t*d*d])
        result = list(code.search_by_sequence(
            problem, 2, [[(2, 0), (1, 1), (0, 2)]], J=J, mode='together'))
        self.assertEqual(len(result), 1)
        ideal = result[0]
        self.assertEqual(problem.num_params(ideal), 1)
        self.assertEqual(ideal, J)
        for value in (0, 1, -1):
            specialize = ideal.ring().hom(problem.R0.gens()+(problem.R0(value),), problem.R0)
            specialized = problem.R0.ideal([specialize(p) for p in ideal.gens()])
            self.assertEqual(sum(specialized.reduce(m) == m
                                 for m in problem.all_monomials((1, 2))), 2)


if __name__ == '__main__':
    unittest.main(verbosity=2)

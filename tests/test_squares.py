"""Independent square-test checks, including a nonzero frozen ideal."""
import contextlib
import io
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import *
from audit.support import load_code

code, namespace = load_code()


class SquareTests(unittest.TestCase):
    def setUp(self):
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()

    def tearDown(self):
        self.output.__exit__(None, None, None)
        namespace.pop('ba', None)

    def problem(self, rank_one=False):
        xs, ys = code.get_defining_variables(QQ, (2, 2))
        T = xs[0]*ys[0]
        if not rank_one:
            T += xs[1]*ys[1]
        return code.BorderApolarity((T, (2, 2), matrix(ZZ, 0, 4), []))

    def quotient_dimension(self, problem, ideal, tm):
        return sum(ideal.reduce(m) == m
                   for m in problem.all_monomials(tm, ideal.ring()))

    def test_low_degree_jet_bound_preserves_three_reduced_points(self):
        problem = self.problem()
        R = PolynomialRing(QQ, 'x0,x1,y0,y1')
        x0, x1, y0, y1 = R.gens()
        I = R.ideal(1)
        for a, b in ((0, 0), (1, 1), (2, 3)):
            I = I.intersection(R.ideal(x1-a*x0, y1-b*y0))
        square = I**2
        # The eventual double-point length is nine, but this piece has dim 8.
        for tm, expected in (((2, 2), 8), ((2, 0), 3),
                             ((0, 2), 3), ((0, 0), 1)):
            with self.subTest(tm=tm):
                self.assertEqual(self.quotient_dimension(problem, square, tm), expected)
                self.assertEqual(problem.square_codimension_lower_bound(3, tm), expected)

    def test_full_square_contains_core_and_new_products(self):
        problem = self.problem()
        R = problem.R0
        a, b, c, d = R.gens()
        K = R.ideal([a*b, c*d])
        N = R.ideal([a*d, b*c])
        I = K+N
        degrees = ((4, 0), (3, 1), (2, 2), (1, 3), (0, 4))
        computed, _ = code.JxiDat(
            problem, (code.square(problem, (I, 0), degrees), 0)).forget_xs()
        # This identity includes K^2, K*N, and N^2.
        self.assertEqual(computed, computed.ring().ideal(I.gens())**2)
        for tm, expected in zip(degrees, (4, 6, 6, 6, 4)):
            with self.subTest(tm=tm):
                self.assertEqual(self.quotient_dimension(problem, computed, tm), expected)
                self.assertEqual(problem.square_codimension_lower_bound(2, tm), expected)

    def test_frozen_core_and_zero_core_retain_reduced_point_ideal(self):
        problem = self.problem()
        R = problem.R0
        a, b, c, d = R.gens()
        K = R.ideal([a*b, c*d])
        I = K+R.ideal([a*d, b*c])
        frozen = code.JDat(problem, K)
        degrees = ((4, 0), (3, 1), (2, 2), (1, 3), (0, 4))
        cases = ((problem.zero, (I, 0)), (frozen, (I, 0)),
                 (problem.zero, (K, 0)), (frozen, (K, 0)), (frozen, None))
        for case, (mod, initial) in enumerate(cases):
            for enabled in (False, True):
                with self.subTest(case=case, square_tests=enabled):
                    candidates = list(problem.get_ideals_for_tm(
                        2, ((1, 1),), ((2, 1), (1, 2)), initial,
                        mod=mod, square_tests=degrees if enabled else ()))
                    self.assertEqual(len(candidates), 1)

    def test_frozen_core_square_can_reject_an_excessive_point_target(self):
        problem = self.problem(rank_one=True)
        R = problem.R0
        a, b, c, d = R.gens()
        I = R.ideal([b, d])
        degrees = ((2, 0), (1, 1), (0, 2))
        for case, mod in enumerate((problem.zero, code.JDat(problem, I))):
            # Degree zero alone cannot distinguish one point from two points.
            with self.subTest(case=case, square_tests=False):
                self.assertEqual(len(list(problem.get_ideals_for_tm(
                    2, ((0, 0),), Jxi=(I, 0), mod=mod))), 1)
            for rank, expected in ((1, 1), (2, 0)):
                with self.subTest(case=case, rank=rank, square_tests=True):
                    self.assertEqual(len(list(problem.get_ideals_for_tm(
                        rank, ((0, 0),), Jxi=(I, 0), mod=mod,
                        square_tests=degrees))), expected)

    def test_square_checks_multiples_of_lower_degree_generators(self):
        problem = self.problem(rank_one=True)
        R = problem.R0
        a, b, c, d = R.gens()
        I = R.ideal([b, d])
        # I^2 has generators only in (2,0), (1,1), and (0,2). Their
        # multiples give dim(S/I^2)_(2,2)=3, below the two-point bound 6.
        for case, mod in enumerate((problem.zero, code.JDat(problem, I))):
            for rank, expected in ((1, 1), (2, 0)):
                with self.subTest(case=case, rank=rank):
                    self.assertEqual(len(list(problem.get_ideals_for_tm(
                        rank, ((0, 0),), Jxi=(I, 0), mod=mod,
                        square_tests=((2, 2),)))), expected)

    def test_nonmonomial_core_and_parameter_specialization(self):
        problem = self.problem()
        R0 = problem.R0
        a, b, c, d = R0.gens()
        K = R0.ideal(a*a-b*b, c*c-d*d)
        g, h = a*c-b*d, a*d-b*c
        values = (0, 1, 2, -1)
        ideals = {}
        for value in values:
            I = K+R0.ideal(g+value*(a*d+b*c), h)
            ideals[value] = I
            with self.subTest(parameter=value):
                # Unrestricted ordinary ideal products provide an independent
                # check of the truncated, parameterized square calculation.
                self.assertEqual(self.quotient_dimension(problem, I**2, (2, 2)),
                                 6 if value == 0 else 5)
        self.assertEqual(problem.square_codimension_lower_bound(2, (2, 2)), 6)
        # Squaring in R/K loses core contributions: its lift is I^2+K.
        self.assertEqual(self.quotient_dimension(
            problem, ideals[0]**2+K, (2, 2)), 2)

        R = problem.get_ring(1)
        a, b, c, d, t = R.gens()
        J = R.ideal(a*a-b*b, c*c-d*d,
                    a*c-b*d+t*(a*d+b*c), a*d-b*c)
        for case, mod in enumerate((problem.zero, code.JDat(problem, K))):
            with self.subTest(case=case, square_tests=False):
                untested = list(problem.get_ideals_for_tm(
                    2, ((1, 1),), Jxi=(J, 1), mod=mod,
                    simplify_existing=False))
                self.assertEqual(len(untested), 1)
                base, _ = problem.get_param_ideal(*untested[0])
                self.assertTrue(base.is_zero())
            with self.subTest(case=case, square_tests=True):
                tested = list(problem.get_ideals_for_tm(
                    2, ((1, 1),), Jxi=(J, 1), mod=mod,
                    square_tests=((2, 2),), simplify_existing=False))
                self.assertEqual(len(tested), 1)
                ideal, xi = tested[0]
                base, _ = problem.get_param_ideal(ideal, xi)
                parameter = base.ring().gen()
                # Allow a nonreduced equation supported at zero. Zero must
                # survive, and every nonzero parameter value must be excluded.
                self.assertEqual(base.radical(), base.ring().ideal(parameter))
                for value in values:
                    fiber = base+base.ring().ideal(parameter-value)
                    self.assertEqual(fiber.ring().one() in fiber, value != 0)
                specialization = ideal.ring().hom(R0.gens()+(R0.zero(),), R0)
                self.assertEqual(R0.ideal([specialization(p) for p in ideal.gens()]),
                                 ideals[0])


if __name__ == '__main__':
    unittest.main(verbosity=2)

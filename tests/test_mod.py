"""Frozen-core quotient checks, including all finite-field chart points."""
import contextlib
from collections import Counter
import io
import itertools
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import *
from audit.support import load_code

code, namespace = load_code()


class FrozenCoreAudit(unittest.TestCase):
    def setUp(self):
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()

    def tearDown(self):
        self.output.__exit__(None, None, None)

    def bilinear_problem(self, field=QQ):
        xs, ys = code.get_defining_variables(field, (2, 2))
        return code.BorderApolarity((xs[0]*ys[0]+xs[1]*ys[1], (2, 2),
                                     matrix(ZZ, 0, 4), []))

    def raising_problem(self, field=QQ, dimension=4):
        R = PolynomialRing(field, 'a', dimension)
        raising = matrix(field, dimension, dimension, {(0, 1): 1})
        return code.BorderApolarity((R.gen(dimension-1)**2, (dimension,),
                                     matrix(ZZ, [[-1]+[0]*(dimension-1)]),
                                     [-raising.T]))

    def component_matrix(self, problem, ideal, tm):
        R = ideal.ring()
        monomials = list(problem.all_monomials(tm, R))
        rows = []
        for p in ideal.gens():
            if not p:
                continue
            degree = problem.polynomial_tm(p)
            difference = tuple(a-b for a, b in zip(tm, degree))
            if min(difference) < 0:
                continue
            for m in problem.all_monomials(difference, R):
                q = p*m
                rows.append([q.monomial_coefficient(n) for n in monomials])
        return matrix(problem.F, len(rows), len(monomials), rows)

    def specialized_components(self, problem, families, tm, core=None):
        """Enumerate actual fibers and compare their ambient vector subspaces."""
        R = problem.zero.R
        result = set()
        for J, xi in families:
            flat, _ = code.JxiDat(problem, (J, xi)).forget_xs()
            for values in itertools.product(problem.F, repeat=xi):
                subs = (R.gens()+tuple(R(v) for v in values)+
                        (R.zero(),)*(flat.ring().ngens()-problem.nvars-xi))
                generators = [p(subs) for p in flat.gens()]
                if any(p and p.is_constant() for p in generators):
                    continue
                ideal = R.ideal(generators)
                if core is not None:
                    self.assertTrue(all(ideal.reduce(p) == 0 for p in core.J.gens()))
                M = self.component_matrix(problem, ideal, tm)
                result.add(tuple(tuple(row) for row in M.row_space().basis_matrix()))
        return result

    def test_nonmonomial_bilinear_core_preserves_all_six_extensions(self):
        problem = self.bilinear_problem(GF(5))
        a, b, c, d = problem.R0.gens()[:4]
        K = problem.R0.ideal([a*d+b*c])
        mod = code.JDat(problem, K)
        direct = list(problem.get_ideals_for_tm(2, ((1, 1),), Jxi=(K, 0)))
        quotient = list(problem.get_ideals_for_tm(2, ((1, 1),), mod=mod))
        D = self.specialized_components(problem, direct, (1, 1), mod)
        Q = self.specialized_components(problem, quotient, (1, 1), mod)
        self.assertEqual(D, Q)
        self.assertEqual(len(Q), 6)  # The six points of P^1(F_5).
        self.assertTrue(all(len(basis) == 2 for basis in Q))
        self.assertEqual(sorted(xi for _, xi in quotient), [0, 1])

    def test_nonmonomial_core_with_raising_preserves_all_37_extensions(self):
        problem = self.raising_problem(GF(5))
        a, b, c, d = problem.R0.gens()[:4]
        K = problem.R0.ideal([a*a, a*b+a*c])
        mod = code.JDat(problem, K)
        direct = list(problem.get_ideals_for_tm(7, ((2,),), ((3,),), Jxi=(K, 0)))
        quotient = list(problem.get_ideals_for_tm(7, ((2,),), ((3,),), mod=mod))
        D = self.specialized_components(problem, direct, (2,), mod)
        Q = self.specialized_components(problem, quotient, (2,), mod)
        self.assertEqual(D, Q)
        self.assertEqual(len(Q), 37)  # P^1(F_5) and P^2(F_5) in two weights.
        self.assertTrue(all(len(basis) == 3 for basis in Q))
        self.assertEqual(sorted(xi for _, xi in quotient), [0, 0, 1, 1, 2])

    def test_quotient_quiver_matrices_are_actual_raising_and_multiplication(self):
        problem = self.raising_problem(GF(5))
        a, b, c, d = problem.R0.gens()[:4]
        mod = code.JDat(problem, problem.R0.ideal([a*a, a*b+a*c]))
        Q = mod.get_quiver_representation(((2,),), ((3,),))

        def signature(source, target, M):
            return (source, target, M.nrows(), M.ncols(), tuple(M.list()))

        def add_operator(expected, tm_from, tm_to, operation):
            for weight, basis in mod.get_vss(tm_from).items():
                images = [mod.J.reduce(code.liftR(operation(v), mod.R)) for v in basis]
                if not any(images):
                    continue
                target_weight = problem.polynomial_weight(next(v for v in images if v))
                target = [code.liftR(v, mod.R) for v in mod.get_vss(tm_to)[target_weight]]
                monomials = sorted(set(m for p in target+images for m in p.monomials()))
                ambient = matrix(problem.F, len(monomials), len(target),
                                 lambda i, j: target[j].monomial_coefficient(monomials[i]))
                image_matrix = matrix(problem.F, len(monomials), len(images),
                                      lambda i, j: images[j].monomial_coefficient(monomials[i]))
                M = ambient.solve_right(image_matrix)
                self.assertEqual(ambient*M, image_matrix)
                expected.append(signature((tm_from, weight), (tm_to, target_weight), M))

        expected = []
        for variable in problem.R0.gens()[:problem.nvars]:
            add_operator(expected, (2,), (3,), lambda v, variable=variable: variable*v)
        for raising in problem.Bxs:
            add_operator(expected, (2,), (2,),
                         lambda v, raising=raising: problem.raise_polynomial(v, raising))
        actual = [signature(v, w, M) for v, w, M in Q.edges(sort=False)]
        self.assertEqual(Counter(actual), Counter(expected))

    def test_explicit_starting_ideal_receives_frozen_core(self):
        problem = self.bilinear_problem()
        a, b, c, d = problem.R0.gens()[:4]
        mod = code.JDat(problem, problem.R0.ideal([a*d+b*c]))
        empty = problem.R0.ideal([])
        families = list(problem.get_ideals_for_tm(2, ((1, 1),), Jxi=(empty, 0), mod=mod))
        self.assertTrue(families)
        for J, xi in families:
            flat, _ = code.JxiDat(problem, (J, xi)).forget_xs()
            for p in mod.J.gens():
                self.assertEqual(flat.reduce(flat.ring()(p)), 0)

    def test_existing_parameter_family_receives_core_without_losing_zero_fiber(self):
        problem = self.bilinear_problem(GF(5))
        a, b, c, d = problem.R0.gens()[:4]
        K = problem.R0.ideal([a*d+b*c])
        mod = code.JDat(problem, K)
        R = problem.get_ring(1)
        a, b, c, d = R.gens()[:4]
        t = R.gen(problem.nvarsx)
        J = R.ideal([a*c-b*d+t*a*d])
        reference = R.ideal(list(J.gens())+[a*d+b*c])
        direct = list(problem.get_ideals_for_tm(2, ((1, 1),), Jxi=(reference, 1)))
        quotient = list(problem.get_ideals_for_tm(2, ((1, 1),), Jxi=(J, 1), mod=mod))
        D = self.specialized_components(problem, direct, (1, 1), mod)
        Q = self.specialized_components(problem, quotient, (1, 1), mod)
        self.assertEqual(D, Q)
        self.assertEqual(len(Q), 5)
        self.assertTrue(all(len(basis) == 2 for basis in Q))

    def test_default_search_preserves_all_requested_component_dimensions(self):
        problem = self.bilinear_problem()
        families = list(code.full_search(problem,2))
        self.assertTrue(families)
        for family in families:
            bounds,_,_ = problem.codimension_bounds(family,2)
            for degree in ((2,0),(1,1),(0,2)):
                self.assertEqual(bounds[degree],[2,2])

    def test_quotient_core_must_belong_to_same_problem(self):
        first, second = self.bilinear_problem(), self.bilinear_problem()
        mod = code.JDat(first, first.R0.ideal([]))
        with self.assertRaises(ValueError):
            list(second.get_ideals_for_tm(2, ((1, 1),), mod=mod))

    def test_core_must_be_multigraded(self):
        problem = self.bilinear_problem()
        a, b, c, d = problem.R0.gens()[:4]
        with self.assertRaises(ValueError):
            code.JDat(problem, problem.R0.ideal([a*a+c*c]))

    def test_core_must_be_weight_homogeneous(self):
        problem = self.raising_problem(dimension=3)
        a, b, c = problem.R0.gens()[:3]
        with self.assertRaises(ValueError):
            code.JDat(problem, problem.R0.ideal([a+b]))

    def test_core_must_be_fixed_by_raising(self):
        problem = self.raising_problem(dimension=3)
        a, b, c = problem.R0.gens()[:3]
        with self.assertRaises(ValueError):
            code.JDat(problem, problem.R0.ideal([b*b]))

    def test_core_must_annihilate_tensor(self):
        problem = self.bilinear_problem()
        a, b, c, d = problem.R0.gens()[:4]
        with self.assertRaises(ValueError):
            code.JDat(problem, problem.R0.ideal([a*c]))

    def test_equivalent_core_generators_normalize_before_validation(self):
        problem = self.raising_problem(dimension=3)
        a, b, c = problem.R0.gens()[:3]
        first = code.JDat(problem, problem.R0.ideal([a+b, a-b]))
        second = code.JDat(problem, problem.R0.ideal([a, b]))
        self.assertEqual(tuple(first.J.gens()), tuple(second.J.gens()))

    def test_extracted_common_core_is_closed_under_raising(self):
        # The constant GB generator v^2*c-u^2*b alone is not fixed by D.
        # Taking its raising orbit remains inside this fixed family.
        P = PolynomialRing(QQ, 'u,v,a,c,b,w')
        raising = matrix(QQ, 6, 6, {(2, 0): 1, (4, 1): 1})
        problem = code.BorderApolarity((P.gen(5)**3, (6,),
                                       matrix(ZZ, [[0, 0, -1, -1, -1, 0]]),
                                       [-raising.T]))
        R = problem.get_ring(1)
        u, v, a, c, b, w = R.gens()[:6]
        t = R.gen(problem.nvarsx)
        J = R.ideal([u*a-v*c, a-t*c, b-t*t*c])
        flat, back = code.JxiDat(problem, (J, 1)).forget_xs()
        for p in J.gens():
            image = problem.raise_polynomial(p, problem.Bxs[0])
            self.assertEqual(flat.reduce(code.liftR(image, flat.ring())), 0)
        J = R.ideal([p(back) for p in flat.groebner_basis(algorithm='libsingular:std')])
        core = problem.ideal_constant_generators(J)
        self.assertFalse(core.is_zero())
        for p in core.gens():
            self.assertEqual(flat.reduce(code.liftR(p, flat.ring())), 0)
            image = problem.raise_polynomial(p, problem.Bxs[0])
            self.assertEqual(core.reduce(image), 0)
        code.JDat(problem, core)


if __name__ == '__main__':
    unittest.main(verbosity=2)

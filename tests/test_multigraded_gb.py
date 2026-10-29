"""Compare native degree pruning with unrestricted Singular computations."""
import itertools as _itertools
from pathlib import Path
import random as pyrandom
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import *
from sage.libs.singular.option import opt, opt_ctx
from multigraded_gb import multigraded_groebner_basis
from audit.support import load_code


class MultigradedBasisTests(unittest.TestCase):
    def ring(self, field=QQ, parameters=1):
        names = ['a', 'b', 'c', 'd']+['t', 's'][:parameters]
        order = TermOrder('degrevlex', 4)
        if parameters:
            order += TermOrder('degrevlex', parameters)
        return PolynomialRing(field, names, order=order)

    def degree(self, p):
        e = p.exponents()[0]
        return (sum(e[:2]), sum(e[2:4]))

    def check_normal_forms(self, I, degrees, parameter_exponents=(0, 1, 3)):
        R = I.ring()
        stats = {}
        basis = multigraded_groebner_basis(I, (2, 2), degrees, statistics=stats)
        full = tuple(I.groebner_basis(algorithm='libsingular:std'))
        self.assertEqual(R.ideal(basis), I)
        maximal = tuple(max(d[i] for d in degrees) for i in range(2))
        checked = 0
        for e in _itertools.product(range(maximal[0]+1), repeat=2):
            for f in _itertools.product(range(maximal[1]+1), repeat=2):
                degree = (sum(e), sum(f))
                if not any(all(a <= b for a, b in zip(degree, d)) for d in degrees):
                    continue
                m = prod(x**k for x, k in zip(R.gens(), e+f))
                for k in parameter_exponents if R.ngens() > 4 else (0,):
                    p = m*R.gen(4)**k if R.ngens() > 4 else m
                    # Pass sequences, not ideals: this must NOT recompute a
                    # full basis of the truncated output before reducing.
                    self.assertEqual(p.reduce(basis), p.reduce(full), (p, degrees))
                    checked += 1
        self.assertGreater(checked, 0)
        return basis, full, stats

    def test_parameter_degree_and_zero_fiber_are_preserved(self):
        R = self.ring()
        a, b, c, d, t = R.gens()
        I = R.ideal(t**31*a+b, a+t**31*b)
        B, _, _ = self.check_normal_forms(I, ((1, 0),))
        self.assertEqual((b*(t**62-1)).reduce(B), 0)
        fiber = R.hom([a, b, c, d, R.zero()], R)
        self.assertEqual(R.ideal([fiber(p) for p in B]), R.ideal(a, b))

    def test_pure_coefficient_equations_and_large_exponents(self):
        R = self.ring(parameters=2)
        a, b, c, d, t, s = R.gens()
        I = R.ideal(t**300*a-b, t**300*b-a, s*s-t)
        B, _, _ = self.check_normal_forms(I, ((1, 0),), (0, 1))
        self.assertEqual((s*s-t).reduce(B), 0)

    def test_nonrectangular_downset_matches_full_basis(self):
        rng = pyrandom.Random(137)
        for case in range(8):
            R = self.ring(GF(101))
            a, b, c, d, t = R.gens()
            forms = [sum(R.base_ring()(rng.randrange(101))*t**rng.randrange(3)*x*y
                         for x in (a, b) for y in (c, d)) for _ in range(3)]
            with self.subTest(case=case):
                B, _, stats = self.check_normal_forms(R.ideal(forms), ((2, 1), (1, 2)))
                self.assertGreater(stats['callbacks'], 0)
                self.assertTrue(all(any(all(a <= b for a, b in zip(self.degree(p), cap))
                                        for cap in ((2, 1), (1, 2))) for p in B if p))

    def test_outside_input_is_retained_for_later_extensions(self):
        R = self.ring()
        a, b, c, d, t = R.gens()
        I = R.ideal(a*c+b*d, a**3+t*b**3)
        B, _, _ = self.check_normal_forms(I, ((1, 1),))
        self.assertIn(a**3+t*b**3, B)
        later = multigraded_groebner_basis(R.ideal(B), (2, 2), ((3, 1),))
        full = tuple(I.groebner_basis(algorithm='libsingular:std'))
        self.assertEqual((a**3*c).reduce(later), (a**3*c).reduce(full))

    def test_inhomogeneous_input_is_rejected(self):
        R = self.ring()
        a, b, c, d, t = R.gens()
        with self.assertRaisesRegex(ValueError, 'homogeneous'):
            multigraded_groebner_basis(R.ideal(a-b*b), (2, 2), ((1, 0),))

    def test_caller_options_are_restored_and_cutoffs_do_not_apply(self):
        R = self.ring()
        a, b, c, d, t = R.gens()
        with opt_ctx:
            opt['deg_bound'] = 1
            opt['red_sb'] = False
            B = multigraded_groebner_basis(R.ideal(t**17*a-b, t**17*b-a),
                                          (2, 2), ((1, 0),))
            self.assertEqual((b*(t**34-1)).reduce(B), 0)
            self.assertEqual(opt['deg_bound'], 1)
            self.assertFalse(opt['red_sb'])

    def test_zero_unit_and_pure_parameter_ideals(self):
        R = self.ring()
        t = R.gen(4)
        for I in (R.ideal(0), R.ideal(1), R.ideal(t*t-1, t+1)):
            with self.subTest(I=I):
                B = multigraded_groebner_basis(I, (2, 2), ((0, 0),))
                self.assertEqual(R.ideal(B), I)

    def test_square_retains_intermediate_relations_in_requested_downset(self):
        code, _ = load_code()
        R0 = PolynomialRing(QQ, 'a0,a1,b0,b1')
        ba = code.BorderApolarity((R0.gen(0)*R0.gen(2), (2, 2), matrix(ZZ, 0, 4), []))
        R = ba.get_ring(1)
        a, b, c, d, t = R.gens()
        I = R.ideal(a*c+t*b*d, a*d)
        B = tuple(code.square(ba, (I, 1), ((2, 3),)).gens())
        full = tuple((I**2).groebner_basis(algorithm='libsingular:std'))
        for e in IntegerVectors(2, 2):
            for f in IntegerVectors(3, 2):
                m = prod(x**k for x, k in zip(R.gens(), tuple(e)+tuple(f)))
                self.assertEqual(m.reduce(B), m.reduce(full))
        self.assertTrue(all(self.degree(p)[1] <= 3 for p in B if p))


if __name__ == '__main__':
    unittest.main()

"""Core-square and mixed-product regressions independent of square jet bounds."""
import contextlib
import io
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import MixedIntegerLinearProgram, PolynomialRing, QQ, matrix

from audit.exact import ExactBinaryProgram
from audit.support import load_code
from square_cuts import add_square_constraints

code, _ = load_code()


class FrozenCoreSquareCuts(unittest.TestCase):
    def setUp(self):
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()

    def tearDown(self):
        self.output.__exit__(None, None, None)

    def problem(self):
        R = PolynomialRing(QQ, 'x,y,z')
        return code.BorderApolarity((R.gen(2)**2, (3,), matrix(QQ, 0, 3), []))

    def structural_model(self, data, sources, targets):
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        stats = add_square_constraints(lp, data, sources, (), targets,
            # These regressions concern unconditional cheap cuts.  Suppress
            # every flag relation, rather than relying on the flag oracle.
            flag_generator=lambda M, graph, **kwargs: ())
        return lp, stats

    def test_actual_core_square_has_more_leading_terms_than_squared_initial_core(self):
        problem = self.problem()
        R = problem.R0
        x, y, z = R.gens()
        K = R.ideal(x*x-y*y, x*y)
        data = code.JDat(problem, K)
        initial_K = R.ideal([p.lm() for p in K.groebner_basis(algorithm='libsingular:std')])
        self.assertNotEqual((initial_K**2).reduce(y**5), 0)
        self.assertEqual((K**2).reduce(y**5), 0)
        # No ordinary degree-zero apolar vectors exist.  The core alone
        # must force y^5 using the actual GB of K^2, beyond (in K)^2.
        lp, stats = self.structural_model(data, ((0,),), ((5,),))
        program = ExactBinaryProgram(lp)
        self.assertEqual(program.get_min((y**5, 2)), 0)
        program.set_max((y**5, 2), 0)
        self.assertFalse(program.feasible())
        self.assertGreater(stats['core_square_constraints'], 0)

    def test_mixed_core_source_products_reach_higher_test_degrees(self):
        problem = self.problem()
        R = problem.R0
        x, y, z = R.gens()
        K = R.ideal(x*x-y*z)
        data = code.JDat(problem, K)
        lp, stats = self.structural_model(data, ((2,),), ((5,),))
        program = ExactBinaryProgram(lp)
        # Selecting y^2 in I/K gives (x^2-yz)y^2 z in I^2 and therefore
        # the leading square monomial x^2 y^2 z.  Neither K^2 nor the
        # section-square (y^2)^2 forces this monomial by divisibility.
        target = x*x*y*y*z
        self.assertNotEqual((R.ideal(x*x)**2).reduce(target), 0)
        self.assertNotEqual(R.ideal(y**4).reduce(target), 0)
        for basis in data.get_vss((2,)).values():
            for p in basis:
                if p.lm() == y*y:
                    program.set_min(p.lm(), 1)
                else:
                    program.set_max(p.lm(), 0)
        program.set_max((target, 2), 0)
        self.assertFalse(program.feasible())
        self.assertGreater(stats['mixed_product_constraints'], 0)
        self.assertGreater(stats['mixed_rank_constraints'], 0)

    def test_known_core_augmented_rank_preserves_both_actual_extensions(self):
        problem = self.problem()
        R = problem.R0
        x, y, z = R.gens()
        K = R.ideal(x-y)
        data = code.JDat(problem, K)
        lp, stats = self.structural_model(data, ((1,),), ((2,),))
        self.assertGreater(stats['core_augmented_rank_families'], 0)
        # The target includes the known line (x-y)^2.  Modulo this line,
        # both y(x-y) and y^2 have nonzero image; the augmented rank cuts
        # must preserve the zero quotient subspace as well as the full one.
        for selected, expected_square_dimension in ((False, 1), (True, 3)):
            I = K+R.ideal(y) if selected else K
            initial_I = R.ideal([p.lm() for p in I.groebner_basis(algorithm='libsingular:std')])
            initial_square = R.ideal([p.lm() for p in (I**2).groebner_basis(algorithm='libsingular:std')])
            program = ExactBinaryProgram(lp)
            for basis in data.get_vss((1,)).values():
                for p in basis:
                    if initial_I.reduce(p.lm()) == 0:
                        program.set_min(p.lm(), 1)
                    else:
                        program.set_max(p.lm(), 0)
            dimension = 0
            for basis in problem.zero.get_vss((2,)).values():
                for p in basis:
                    if initial_square.reduce(p.lm()) == 0:
                        program.set_min((p.lm(), 2), 1)
                        dimension += 1
                    else:
                        program.set_max((p.lm(), 2), 0)
            self.assertEqual(dimension, expected_square_dimension)
            self.assertTrue(program.feasible())


if __name__ == '__main__':
    unittest.main(verbosity=2)

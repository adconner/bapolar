"""Independent algebra checks. Run with: make test"""
import contextlib
import io
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import *
from audit.support import load_code, determinant_tensor

code, namespace = load_code()


class InputSymmetryChecks(unittest.TestCase):
    def test_accepts_tensor_fixed_by_nontrivial_torus(self):
        R = PolynomialRing(QQ, 'x,y,z')
        x, y, z = R.gens()
        weights = matrix(ZZ, [[1, -1, 0], [2, -2, 0]])
        problem = code.BorderApolarity((x*y+z*z, (3,), weights, []))
        self.assertEqual(problem.vwts, -weights)

    def test_checks_every_support_monomial_and_torus_row(self):
        R = PolynomialRing(QQ, 'x,y,z')
        x, y, z = R.gens()
        for row in ([1, 0, 0], [0, 1, 0]):
            with self.subTest(row=row):
                weights = matrix(ZZ, [[0, 0, 0], row])
                with self.assertRaisesRegex(ValueError, 'torus must fix the tensor'):
                    code.BorderApolarity((x**3+y**3, (3,), weights, []))

    def test_rejects_nonzero_tensor_character(self):
        R = PolynomialRing(QQ, 'x,y')
        with self.assertRaisesRegex(ValueError, 'torus must fix the tensor'):
            code.BorderApolarity((R.gen(0)**3, (2,), matrix(ZZ, [[1, 0]]), []))

    def test_support_check_does_not_reduce_characters_modulo_characteristic(self):
        R = PolynomialRing(GF(3), 'x,y')
        # The infinitesimal torus derivation kills x^3, but its character is 3.
        with self.assertRaisesRegex(ValueError, 'torus must fix the tensor'):
            code.BorderApolarity((R.gen(0)**3, (2,), matrix(ZZ, [[1, 0]]), []))

    def test_raising_check_uses_supplied_primal_action(self):
        R = PolynomialRing(QQ, 'x,y')
        primal = matrix(QQ, 2, 2, {(0, 1): 1})
        info = (R.gen(0)**2, (2,), matrix(ZZ, 0, 2))
        problem = code.BorderApolarity(info+([primal],))
        self.assertEqual(problem.Bxs, [-primal.T])
        with self.assertRaisesRegex(ValueError, 'primal raising operator 0'):
            code.BorderApolarity(info+([-primal.T],))

    def test_raising_check_allows_cancellation_between_tensor_terms(self):
        R = PolynomialRing(QQ, 'a0,a1,b0,b1')
        a0, a1, b0, b1 = R.gens()
        primal = matrix(QQ, 4, 4, {(0, 1): 1, (3, 2): -1})
        weights = matrix(ZZ, [[1, 0, -1, 0]])
        problem = code.BorderApolarity((a0*b0+a1*b1, (2, 2), weights, [primal]))
        self.assertEqual(problem.raise_polynomial(problem.T, primal), 0)

    def test_checks_every_raising_operator_before_lie_basis_expansion(self):
        R = PolynomialRing(QQ, 'x,y')
        valid = matrix(QQ, 2, 2, {(0, 1): 1})
        for basis in (True, False):
            with self.subTest(basis=basis):
                with self.assertRaisesRegex(ValueError, 'primal raising operator 1'):
                    code.BorderApolarity((R.gen(0)**2, (2,), matrix(ZZ, 0, 2),
                                          [valid, valid.T]), basis=basis)


class AlgebraAudit(unittest.TestCase):
    def setUp(self):
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()

    def tearDown(self):
        self.output.__exit__(None, None, None)
        namespace.pop('ba', None)

    def simple_problem(self, dims=(2, 2)):
        xs = code.get_defining_variables(QQ, dims)
        T = sum(prod(block[i] for block in xs) for i in range(min(dims)))
        return code.BorderApolarity((T, dims, matrix(ZZ, 0, sum(dims)), []))

    def test_instances_do_not_depend_on_global_ba(self):
        first = code.BorderApolarity(code.matrixmult_ti(2, 2, 2))
        self.assertEqual(first.tm_dim_tperp((1, 1, 0)), 12)
        namespace['ba'] = code.BorderApolarity(code.matrixmult_ti(2, 3, 3))
        self.assertEqual(first.tm_dim_tperp((1, 0, 1)), 12)
        self.assertEqual(len(first.zero.get_vs((2, 0, 0))), 10)
        first.zero.get_quiver_representation(((1, 1, 0),), ((2, 1, 0),))

    def test_annihilators_against_full_catalecticants(self):
        for info in (code.matrixmult_ti(2, 2, 3), determinant_tensor(code)):
            problem = code.BorderApolarity(info)
            for tm in ((1, 0, 0), (1, 1, 0), (1, 1, 1), (2, 0, 0)):
                operators = list(problem.all_monomials(tm))
                derivatives = []
                for op in operators:
                    p = problem.T
                    for i, k in op.exponents()[0].sparse_iter():
                        for _ in range(k):
                            p = p.derivative(p.parent().gen(i))
                    derivatives.append(p)
                monomials = sorted(set(m for p in derivatives for m in p.monomials()))
                rank = matrix(QQ, len(monomials), len(operators),
                              lambda i, j: derivatives[j].monomial_coefficient(monomials[i])).rank()
                self.assertEqual(problem.tm_dim_tperp(tm), len(operators) - rank)

    def test_published_weight_multiplicities(self):
        for info, expected in ((code.matrixmult_ti(3, 3, 3), {1: 54, 2: 9}),
                               (determinant_tensor(code), {1: 9, 2: 18, 3: 9})):
            problem = code.BorderApolarity(info)
            from collections import Counter
            self.assertEqual(dict(Counter(map(len, problem.zero.get_vss((1, 1, 0)).values()))), expected)

    def test_codimension_bounds_reduce_generators(self):
        problem = self.simple_problem()
        a, b, c, d = problem.R0.gens()
        J = problem.R0.ideal([a+b, a], side='twosided')
        self.assertEqual(problem.codimension_bounds((J, 0), 1)[0],
                         {(1, 0): [0, 0], (0, 1): [2, 2]})

    def test_parameter_capacity_and_active_count(self):
        problem = self.simple_problem()
        R = problem.get_ring(3)  # storage has four parameters
        t = R.gens()[problem.nvarsx:]
        J = R.ideal([t[0]+t[1]], side='twosided')
        self.assertEqual(problem.family_dimension(J, 3), 2)

    def test_parameter_degree_does_not_truncate_low_multidegree_relations(self):
        problem = self.simple_problem()
        R = problem.get_ring(1)
        a, b, t = R.gen(0), R.gen(1), R.gens()[-1]
        J = R.ideal([a*a*t**20+a*b, a*b*t**20+a*a], side='twosided')
        candidates = list(problem.get_ideals_for_tm(2, ((2, 0),), Jxi=(J, 1)))
        self.assertTrue(candidates)
        for K, xi in candidates:
            Kflat, _ = code.JxiDat(problem, (K, xi)).forget_xs()
            self.assertEqual(Kflat.reduce(Kflat.ring().gens()[-1]**40-1), 0)
            self.assertEqual(problem.family_dimension(K, xi), 0)

    def test_mixed_degree_search_skips_products_already_in_fixed_ideal(self):
        R = PolynomialRing(QQ, 'a0,a1,a2')
        raising = matrix(QQ, 3, 3, {(0, 1): 1})
        problem = code.BorderApolarity((R.gen(2), (3,), matrix(ZZ, [[-1, 0, 0]]), [-raising.T]))
        mod = code.JDat(problem, problem.R0.ideal([problem.R0.gen(0)**2]))
        self.assertTrue(list(problem.get_ideals_for_tm(1, ((1,), (2,)), mod=mod)))

    def test_codimension_test_checks_multiples_of_parameterized_lower_generators(self):
        R = PolynomialRing(QQ, 'a0,a1,a2')
        problem = code.BorderApolarity((R.gen(2), (3,), matrix(ZZ, 0, 3), []))
        S = problem.get_ring(1)
        a, b, c, t = S.gens()
        candidates = list(problem.get_ideals_for_tm(2, (), ((2,),), Jxi=(S.ideal(t*a,t*b), 1)))
        self.assertEqual(len(candidates), 1)
        J, xi = candidates[0]
        self.assertEqual(xi, 0)
        self.assertTrue(J.is_zero())

    def test_lie_orbit_closes_under_derivations_without_inverting_parameters(self):
        problem = code.BorderApolarity(code.matrixmult_ti(2, 2, 2))
        R = problem.get_ring(1)
        a, b, c = R.gen(0), R.gen(1), R.gen(4)
        p = a*c+R.gens()[-1]*b*c
        orbit = problem.lie_orbit(p)
        actual = R.ideal(orbit)
        self.assertEqual(actual.reduce(p), 0)
        for q in orbit:
            for x in problem.Bxs:
                self.assertEqual(actual.reduce(problem.raise_polynomial(q,x)), 0)
        # Parameter zero is a valid specialization; closure must not invert t.
        tensor_ring = problem.zero.R
        specialized = tensor_ring.ideal([q(tensor_ring.gens()+(tensor_ring.zero(),)) for q in orbit])
        expected = tensor_ring.ideal([code.liftR(q,tensor_ring) for q in
                                      problem.lie_orbit(problem.R0.gen(0)*problem.R0.gen(4))])
        self.assertEqual(specialized, expected)

    def test_working_rings_are_commutative_and_initial_closure_is_explicit(self):
        R = PolynomialRing(QQ, 'a0,a1,a2')
        raising = matrix(QQ, 3, 3, {(0, 1): 1})
        problem = code.BorderApolarity((R.gen(2), (3,), matrix(ZZ, [[-1, 0, 0]]), [-raising.T]))
        self.assertTrue(problem.R0.is_commutative())
        self.assertTrue(problem.get_ring(3).is_commutative())
        self.assertEqual(problem.nvarsx, problem.nvars)
        a, b, c = problem.R0.gens()
        candidates = list(problem.get_ideals_for_tm(1, ((1,),), Jxi=(problem.R0.ideal(b), 0)))
        self.assertEqual(len(candidates), 1)
        J, xi = candidates[0]
        self.assertEqual(J.reduce(a), 0)
        self.assertEqual(J.reduce(b), 0)

    def test_borel_degeneration_uses_matrix_exponentials_and_torus(self):
        R = PolynomialRing(QQ, 'a0,a1')
        problem = code.BorderApolarity((R.gen(1), (2,), matrix(ZZ, [[-1, 0]]), []))
        I = code.get_ideal_from_points(problem, [[[1, 1]]])
        fixed = code.ideal_to_borel_fixed(problem, I)
        self.assertEqual(fixed, fixed.ring().ideal(fixed.ring().gen(0)))
        # A Jordan block requires the quadratic term of exp(x).
        R = PolynomialRing(QQ, 'a0,a1,a2,a3')
        raising = matrix(QQ, 4, 4, {(0, 1): 1, (1, 2): 1})
        problem = code.BorderApolarity((R.gen(3), (4,), matrix(ZZ, [[-2, -1, 0, 0]]), [-raising.T]))
        I = code.get_ideal_from_points(problem, [[[1, 1, 1, 1]]])
        fixed = code.ideal_to_borel_fixed(problem, I)
        for g in fixed.gens():
            self.assertEqual(fixed.reduce(problem.raise_polynomial(g, problem.Bxs[0])), 0)

    def test_hilbert_series_with_one_dimensional_factor(self):
        problem = self.simple_problem((1, 2))
        h = problem.target_hilbert_series(3)
        t, u = h.parent().gens()
        self.assertEqual(h, (1+2*u+3*u**2/(1-u))/(1-t))

    def test_total_hilbert_series_does_not_certify_multigrading(self):
        problem = self.simple_problem()
        R = PolynomialRing(QQ, 'a,b,c,d')
        a, b, c, d = R.gens()
        I = R.ideal(a*c, a*d, b*c, b*d)
        self.assertEqual(I.hilbert_series(), problem.target_hilbert_series_td(2))
        self.assertNotEqual(problem.multigraded_hilbert_series(I), problem.target_hilbert_series(2))
        genuine = R.ideal(a*b, a*d, b*c, c*d)
        self.assertEqual(problem.multigraded_hilbert_series(genuine), problem.target_hilbert_series(2))

    def test_partial_polarization_roundtrip(self):
        xs, ys = code.get_defining_variables(QQ, (2, 3))
        T = xs[0]**2*xs[1]*ys[0]*ys[2] + xs[1]**3*ys[1]**2
        polarized = code.tensor_polarize((T, (2, 3)), [[2, 1], [1, 1]])
        self.assertEqual(code.tensor_deg(polarized), (2, 1, 1, 1))
        recovered, dims = code.tensor_symmetrize(polarized, [[0, 1], [2, 3]])
        self.assertEqual(dims, (2, 3))
        self.assertEqual(recovered, recovered.parent()(T))

    def test_matrix_subspace_roundtrip(self):
        T, dims = code.matrixmult(2, 2, 3)
        slices = code.flatten_to_matrix_subspace((T, dims), [1], [2])
        restored, rdims = code.tensor_fromL(slices)
        self.assertEqual(rdims, dims)
        self.assertEqual(list(code.Tdict((restored, rdims))), list(code.Tdict((T, dims))))

    def test_coordinate_permutation_preserves_coefficient_field(self):
        F = GF(101)
        xs, ys = code.get_defining_variables(F, (2, 2))
        result, dims = code.tensor_random_permute_coordinates((xs[0]*ys[0], (2, 2)))
        self.assertEqual(result.base_ring(), F)

    def test_zero_hyperplane_input(self):
        M = matrix(QQ, 2, 3)
        self.assertEqual(code.best_hyperplane(M), [(0, 0)])
        self.assertEqual(code.best_hyperplane_approx(M), vector(RDF, 2))

    def test_koszul_bound_is_invariant_under_global_rational_scaling(self):
        T, dims = code.matrixmult(1, 2, 1)
        for scalar in (QQ(1), QQ(32003), QQ(1)/32003):
            self.assertEqual(code.koszul_lower_bound((scalar*T, dims), 0), 2)

    def test_square_bound_preserves_three_reduced_points(self):
        problem = self.simple_problem()
        R = PolynomialRing(QQ, 'x0,x1,y0,y1')
        x0, x1, y0, y1 = R.gens()
        I = R.ideal(1)
        for a, b in ((0, 0), (1, 1), (2, 3)):
            I = I.intersection(R.ideal(x1-a*x0, y1-b*y0))
        I2 = I**2
        monomials = [x0**(2-i)*x1**i*y0**(2-j)*y1**j for i in range(3) for j in range(3)]
        self.assertEqual(sum(I2.reduce(m) == m for m in monomials), 8)
        self.assertEqual(problem.square_codimension_lower_bound(3, (2, 2)), 8)
        self.assertEqual(problem.square_codimension_lower_bound(2, (2, 2)), 6)
        self.assertEqual(problem.square_codimension_lower_bound(3, (0, 0)), 1)

    def test_square_matches_commutative_ideal_product(self):
        problem = self.simple_problem()
        a, b, c, d = problem.R0.gens()
        J = problem.R0.ideal([a*c+a*d, c*c], side='twosided')
        direct, _ = code.JxiDat(problem, (J, 0)).forget_xs()
        computed, _ = code.JxiDat(problem, (code.square(problem, (J, 0)), 0)).forget_xs()
        self.assertEqual(computed, direct**2)
        higher = code.square(problem, (J, 0), [(3, 3)])
        higher, _ = code.JxiDat(problem, (higher, 0)).forget_xs()
        for m in problem.all_monomials((3, 3), direct.ring()):
            self.assertEqual(higher.reduce(m), (direct**2).reduce(m))

    def test_flag_inequalities_on_actual_subspace_inclusions(self):
        set_random_seed(928)
        F = GF(101)
        for nrows, ncols in ((2, 2), (3, 4), (4, 3)):
            for _ in range(5):
                M = random_matrix(F, nrows, ncols)
                graph = DiGraph([range(ncols), [(i, i+1) for i in range(ncols-1)]],
                                format='vertices_and_edges')
                inequalities = list(code.get_flag_inequalities2(M, graph))
                for dim in range(ncols+1):
                    U = random_matrix(F, dim, ncols).row_space()
                    V = (M*U.basis_matrix().T).column_space()
                    upivots = {ncols-1-i for i in U.basis_matrix()[:, ::-1].pivots()}
                    vpivots = {nrows-1-i for i in V.basis_matrix()[:, ::-1].pivots()}
                    for rows, cols in inequalities:
                        self.assertLessEqual(len(upivots.intersection(cols)), len(vpivots.intersection(rows)))

    def test_empty_lazy_product(self):
        self.assertEqual(list(code.lproduct()), [()])

    def test_small_positive_control_and_M2_obstruction(self):
        problem = self.simple_problem()
        candidates = list(problem.get_ideals_for_tm(2, ((1, 1),), ((2, 1), (1, 2))))
        self.assertTrue(candidates)
        m2 = code.BorderApolarity(code.matrixmult_ti(2, 2, 2))
        self.assertEqual(list(m2.get_ideals_for_tm(6, ((1, 1, 0),), ((2, 1, 0), (1, 2, 0)))), [])

    def test_empty_family_with_retained_high_degree_generator(self):
        problem = self.simple_problem()
        R = problem.R0
        J = R.ideal([R.one(), R.gen(0)**5], side='twosided')
        self.assertEqual(list(problem.get_ideals_for_tm(2, ((1, 1),), Jxi=(J, 0))), [])

    def test_individual_search_keeps_components_with_empty_complements(self):
        problem = self.simple_problem((2, 2, 2))
        degrees = [(1, 1, 0), (1, 0, 1), (0, 1, 1)]
        candidates = list(code.search_by_sequence(problem, 2, [degrees]))
        self.assertTrue(candidates)
        for candidate in candidates:
            for tm in degrees:
                self.assertEqual(len(code.JxiDat(problem, candidate).normal_basis_tm(tm)), 2)

    def test_square_constraints_use_conjunctions(self):
        from sage.numerical.linear_functions import LinearFunction
        problem = self.simple_problem()
        lp = problem.zero.get_linear_program(2, ((1, 1),), square_tests=((2, 2),))
        self.assertFalse(any(isinstance(key, LinearFunction) for key in lp.default_variable().keys()))
        lp.solve()

    def test_exact_boolean_feasibility_respects_bounds(self):
        from audit.exact import ExactBinaryProgram
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        lp.add_constraint(lp['x']+lp['y'] == 1)
        exact = ExactBinaryProgram(lp)
        self.assertTrue(exact.feasible())
        exact.set_min('x', 1)
        exact.set_min('y', 1)
        self.assertFalse(exact.feasible())
        exact.set_min('y', 0)
        self.assertTrue(exact.feasible())

    def test_solver_failure_is_not_reported_as_infeasibility(self):
        from types import SimpleNamespace
        from sage.numerical.mip import MIPSolverException
        def failed_solve():
            raise MIPSolverException('time limit')
        model = SimpleNamespace(getStatus=lambda: 'timelimit')
        program = code.BinaryProgram.__new__(code.BinaryProgram)
        program.lp = SimpleNamespace(solve=failed_solve,
                                     get_backend=lambda: SimpleNamespace(_get_model=lambda: model))
        with self.assertRaises(MIPSolverException):
            program.feasible()
        model.getStatus = lambda: 'infeasible'
        self.assertFalse(program.feasible())

    def test_z3_adapter_preserves_fractional_constraints_and_variable_bounds(self):
        import z3
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        lp.add_constraint(lp['x'] >= 0.5)
        lp.add_constraint(lp['x'] <= 0)
        self.assertEqual(code.ip_to_z3(lp).check(), z3.unsat)
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        lp.add_constraint(lp['x'] == 0)
        lp.set_min(lp['x'], 1)
        self.assertEqual(code.ip_to_z3(lp).check(), z3.unsat)
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        lp.add_constraint(lp['x'] >= 0)
        lp.add_constraint(lp.sum([]) <= 0)
        self.assertEqual(code.ip_to_z3(lp).check(), z3.sat)


if __name__ == '__main__':
    unittest.main(verbosity=2)

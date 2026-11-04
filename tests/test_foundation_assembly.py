"""Checks for ordinary quiver-constraint assembly with parallel arrows."""
import contextlib
import io
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import *
from audit.exact import ExactBinaryProgram
from audit.support import load_code

code, namespace = load_code()


class FoundationAssemblyTests(unittest.TestCase):
    def setUp(self):
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()

    def tearDown(self):
        self.output.__exit__(None, None, None)

    def parallel_arrow_program(self, matrices):
        R = PolynomialRing(QQ, 'x0,x1,y0,y1')
        # Match get_vss: each flag basis has increasing leading monomials.
        source_basis = [R.gen(1), R.gen(0)]
        target_basis = [R.gen(3), R.gen(2)]
        source, target = ((1,), (0,)), ((2,), (0,))
        Q = DiGraph(multiedges=True)
        Q.add_vertices([source, target])
        for M in matrices:
            Q.add_edge(source, target, M)
        data = SimpleNamespace(
            J=R.ideal(), get_quiver_representation=lambda tms, tmcs: Q,
            get_vss=lambda tm: {(0,): source_basis if tm == (1,) else target_basis})
        lp = code.JDat.get_linear_program_except_r(
            data, ((1,), (2,)), search_bound=oo)
        for basis in (source_basis, target_basis):
            lp.add_constraint(lp.sum(lp[v] for v in basis) == 1)
        return lp, source_basis, target_basis

    def assert_line_incidence_empty(self, matrices):
        """Check all four line charts symbolically over QQ, hence over QQbar."""
        R = PolynomialRing(QQ, 'u,v')
        u, v = R.gens()
        for source in ((R.one(), R.zero()), (u, R.one())):
            for target in ((R.one(), R.zero()), (v, R.one())):
                equations = []
                for M in matrices:
                    image = M.change_ring(R)*vector(R, source)
                    equations.append(image[0]*target[1]-image[1]*target[0])
                self.assertIn(R.one(), R.ideal(equations))

    def test_adding_parallel_arrow_keeps_existing_flag_obstruction(self):
        I = identity_matrix(QQ, 2)
        E12 = matrix(QQ, [[0, 1], [0, 0]])
        E21 = E12.T
        for matrices in ((I, E12), (I, E12, E21)):
            lp, source, target = self.parallel_arrow_program(matrices)
            bp = ExactBinaryProgram(lp)
            # Last-pivot lines are (u,1),(v,1). E12(u,1)=(1,0),
            # which cannot lie in a last-pivot target line.
            bp.set_min(source[1], 1)
            bp.set_min(target[1], 1)
            self.assertFalse(bp.feasible())
        self.assert_line_incidence_empty((I, E12, E21))
        lp, _, _ = self.parallel_arrow_program((I, E12, E21))
        self.assertFalse(ExactBinaryProgram(lp).feasible())
        # A genuine common line must remain: I and E12 both preserve e1.
        lp, source, target = self.parallel_arrow_program((I, E12))
        bp = ExactBinaryProgram(lp)
        bp.set_min(source[0], 1)
        bp.set_min(target[0], 1)
        self.assertTrue(bp.feasible())

    def quadratic_problem(self):
        R = PolynomialRing(QQ, 'x,y,z')
        return code.BorderApolarity((R.gen(2)**2, (3,), matrix(ZZ, 0, 3), []))

    def test_actual_core_parallel_multiplication_obstruction(self):
        problem = self.quadratic_problem()
        x, y, z = problem.R0.gens()
        core = code.JDat(problem, problem.R0.ideal(y*y, x*z, y*z-x*x))
        Q = core.get_quiver_representation(((1,),), ((2,),))
        matrices = [M for _, _, M in Q.edges(sort=False)]
        self.assertEqual(len(matrices), 3)
        # The two projections and swap have no compatible pair of lines.
        expected = (matrix(QQ, [[1, 0], [0, 0]]),
                    matrix(QQ, [[0, 0], [0, 1]]),
                    matrix(QQ, [[0, 1], [1, 0]]))
        self.assertEqual(sorted(tuple(M.list()) for M in matrices),
                         sorted(tuple(M.list()) for M in expected))
        self.assert_line_incidence_empty(matrices)
        lp = core.get_linear_program(2, ((1,),), ((2,),), search_bound=oo)
        self.assertFalse(ExactBinaryProgram(lp).feasible())
        self.assertEqual(list(problem.get_ideals_for_tm(
            2, ((1,),), ((2,),), mod=core)), [])

    def test_actual_core_with_two_point_completions_remains_feasible(self):
        problem = self.quadratic_problem()
        x, y, z = problem.R0.gens()
        core = code.JDat(problem, problem.R0.ideal(x*y, x*z, y*z))
        lp = core.get_linear_program(2, ((1,),), ((2,),), search_bound=oo)
        self.assertTrue(ExactBinaryProgram(lp).feasible())
        candidates = list(problem.get_ideals_for_tm(
            2, ((1,),), ((2,),), mod=core))
        self.assertEqual(len(candidates), 2)

    def test_check_components_need_no_ordered_basis(self):
        problem = self.quadratic_problem()
        R = problem.R0
        x, y, z = R.gens()
        K = R.ideal(x*y, x*z, y*z)
        core = code.JDat(problem, K)
        expected = {tuple(R.ideal(x, y*z).groebner_basis()),
                    tuple(R.ideal(y, x*z).groebner_basis())}

        def allow_only_searched_degrees(original):
            def ordered_basis(tm):
                if tm == (2,):
                    raise AssertionError('a check-only component needs no ordered basis')
                return original(tm)
            return ordered_basis

        with patch.object(problem.zero, 'get_vs',
                          allow_only_searched_degrees(problem.zero.get_vs)), \
             patch.object(core, 'get_vs', allow_only_searched_degrees(core.get_vs)):
            for mod in (problem.zero, core):
                with self.subTest(frozen_core=mod is core):
                    candidates = list(problem.get_ideals_for_tm(
                        2, ((1,),), ((2,),), J=K, mod=mod))
                    self.assertTrue(all(problem.num_params(J) == 0 for J in candidates))
                    actual = {tuple(R.ideal(J.gens()).groebner_basis())
                              for J in candidates}
                    self.assertEqual(actual, expected)


if __name__ == '__main__':
    unittest.main(verbosity=2)

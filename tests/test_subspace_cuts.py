"""Independent subrepresentation witnesses for intersection-dimension cuts."""
import contextlib
import io
import itertools
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import *
from audit.support import load_code
from subspace_cuts import add_subspace_constraints

code, namespace = load_code()


class SubspaceCutsTests(unittest.TestCase):
    def setUp(self):
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()

    def tearDown(self):
        self.output.__exit__(None, None, None)

    def two_vertex_data(self, F, matrices):
        n, m = matrices[0].ncols(), matrices[0].nrows()
        R = PolynomialRing(F, ['x%d' % i for i in range(n)]+
                          ['y%d' % i for i in range(m)])
        v, w = ((1,), (0,)), ((2,), (0,))
        bases = {v: tuple(reversed(R.gens()[:n])), w: tuple(reversed(R.gens()[n:]))}
        Q = DiGraph(multiedges=True)
        Q.add_vertices([v, w])
        for M in matrices:
            Q.add_edge(v, w, M)
        data = SimpleNamespace(ba=SimpleNamespace(F=F),
            get_vss=lambda tm: {(0,): bases[v if tm == (1,) else w]},
            get_quiver_representation=lambda tms, tmcs: Q)
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        for basis in bases.values():
            for p in basis:
                lp[p]
        return data, lp, bases, Q

    def assert_actual_witness(self, lp, system, bases, subspaces):
        values = {}
        for vertex, basis in bases.items():
            U = subspaces[vertex]
            E = U.ambient_vector_space()
            previous = 0
            for i, key in enumerate(basis):
                current = U.intersection(E.subspace(E.basis()[:i+1])).dimension()
                variable = lp[key]
                index = next(iter(variable.dict()))
                values[index] = current-previous
                previous = current
        for ident, variable in system.integer_variables.items():
            vertex = ident[0]
            index = next(iter(variable.dict()))
            values[index] = subspaces[vertex].intersection(system.subspaces[ident]).dimension()
        for ident, expr in system.expressions.items():
            actual = sum(c*(1 if i == -1 else values[i]) for i, c in expr.dict().items())
            self.assertEqual(actual, subspaces[ident[0]].intersection(system.subspaces[ident]).dimension())
        for lower, (indices, coefficients), upper in lp.constraints():
            actual = sum(c*values[i] for i, c in zip(indices, coefficients))
            self.assertTrue(lower is None or lower <= actual)
            self.assertTrue(upper is None or actual <= upper)

    def test_every_binary_field_map_preserves_all_actual_subrepresentations(self):
        F = GF(2)
        E = VectorSpace(F, 2)
        all_spaces = tuple(S for d in range(3) for S in E.subspaces(d))
        checked = 0
        for entries in itertools.product(F, repeat=4):
            A = matrix(F, 2, 2, entries)
            data, lp, bases, Q = self.two_vertex_data(F, [A])
            original_keys = set(lp.default_variable().keys())
            system = add_subspace_constraints(lp, data, ((1,),), ((2,),), budget=8)
            self.assertEqual(set(lp.default_variable().keys()), original_keys)
            for U, W in itertools.product(all_spaces, repeat=2):
                if not (A*U.basis_matrix().T).column_space().is_subspace(W):
                    continue
                self.assert_actual_witness(lp, system, bases,
                                          dict(zip(bases, (U, W))))
                checked += 1
        self.assertGreater(checked, 100)

    def test_parallel_maps_and_every_budget_preserve_actual_witnesses(self):
        F = GF(3)
        matrices = [matrix(F, [[1, 0], [1, 0]]),
                    matrix(F, [[1, 0], [0, 0]])]
        E = VectorSpace(F, 2)
        all_spaces = tuple(S for d in range(3) for S in E.subspaces(d))
        for budget in (0, 1, 4, 16):
            data, lp, bases, Q = self.two_vertex_data(F, matrices)
            system = add_subspace_constraints(lp, data, ((1,),), ((2,),), budget)
            self.assertLessEqual(len(system.integer_variables), budget)
            for U, W in itertools.product(all_spaces, repeat=2):
                if all((A*U.basis_matrix().T).column_space().is_subspace(W) for A in matrices):
                    self.assert_actual_witness(lp, system, bases,
                                              dict(zip(bases, (U, W))))

    def test_plane_intersections_and_preimages_preserve_all_witnesses(self):
        F = GF(2)
        matrices = [matrix(F, [[1, 0, 0], [0, 1, 0], [1, 1, 0]]),
                    matrix(F, [[1, 0, 1], [0, 1, 1], [0, 0, 0]])]
        E = VectorSpace(F, 3)
        all_spaces = tuple(S for d in range(4) for S in E.subspaces(d))
        for budget in (4, 16):
            data, lp, bases, Q = self.two_vertex_data(F, matrices)
            system = add_subspace_constraints(lp, data, ((1,),), ((2,),), budget)
            for U, W in itertools.product(all_spaces, repeat=2):
                if all((A*U.basis_matrix().T).column_space().is_subspace(W) for A in matrices):
                    self.assert_actual_witness(lp, system, bases,
                                              dict(zip(bases, (U, W))))

    def test_nonmonomial_frozen_core_reduced_point_witness(self):
        xs, ys = code.get_defining_variables(QQ, (2, 2))
        problem = code.BorderApolarity((xs[0]*ys[0]+xs[1]*ys[1],
                                        (2, 2), matrix(ZZ, 0, 4), []))
        R = problem.R0
        a, b, c, d = R.gens()
        K = R.ideal(a*a-b*b, c*c-d*d)
        I = K+R.ideal(a*c-b*d, a*d-b*c)
        data = code.JDat(problem, K)
        tms, tmcs = ((1, 1),), ((2, 1), (1, 2))
        lp = data.get_linear_program(2, tms, tmcs)
        original_keys = set(lp.default_variable().keys())
        system = add_subspace_constraints(lp, data, tms, tmcs, budget=16)
        self.assertEqual(set(lp.default_variable().keys()), original_keys)
        bases, subspaces = {}, {}
        for tm in tms+tmcs:
            vs = data.get_vss(tm)[()]
            vertex = tm, ()
            bases[vertex] = tuple(p.lm() for p in vs)
            polynomials = []
            for p in I.gens():
                diff = tuple(x-y for x, y in zip(tm, problem.polynomial_tm(p)))
                if min(diff) < 0:
                    continue
                for m in problem.all_monomials(diff):
                    reduced = data.J.reduce(code.liftR(p*m, data.R))
                    if reduced:
                        polynomials.append(code.liftR(reduced, R))
            M = code.get_matrix_for_submodule(vs, polynomials)
            subspaces[vertex] = M.column_space()
        self.assert_actual_witness(lp, system, bases, subspaces)
        lp.solve()

    def test_joint_images_strengthen_one_column_flag_cuts(self):
        F = QQ
        R = PolynomialRing(F, 'x', 10)
        target = ((2,), (0,))
        bases = {((1,), (i,)): (R.gen(i),) for i in range(5)}
        bases[target] = tuple(R.gens()[5:])
        Q = DiGraph(multiedges=True)
        for i in range(5):
            Q.add_edge(((1,), (i,)), target,
                       matrix(F, 5, 1, [(i+1)**j for j in range(5)]))
        data = SimpleNamespace(J=R.ideal(), ba=SimpleNamespace(F=F),
            get_vss=lambda tm: ({(i,): bases[((1,), (i,))] for i in range(5)}
                               if tm == (1,) else {(0,): bases[target]}),
            get_quiver_representation=lambda tms, tmcs: Q)
        lp = code.JDat.get_linear_program_except_r(
            data, ((1,),), ((2,),), relation_size_bound=1)
        for vertex, basis in bases.items():
            for i, key in enumerate(basis):
                value = 1 if vertex != target or i > 0 else 0
                lp.set_min(lp[key], value)
                lp.set_max(lp[key], value)
        lp.solve()  # All single-column flag cuts admit this pattern.
        add_subspace_constraints(lp, data, ((1,),), ((2,),), budget=8)
        from sage.numerical.mip import MIPSolverException
        with self.assertRaises(MIPSolverException):
            lp.solve()
        self.assertEqual(str(lp.get_backend()._get_model().getStatus()), 'infeasible')

    def test_parallel_span_completion_strengthens_the_original_flag_lattice(self):
        I = identity_matrix(QQ, 2)
        N = matrix(QQ, [[0, 1], [0, 0]])
        for derived, automatic, expected in ((False, False, True),
                                              (True, False, False),
                                              (False, True, False)):
            matrices = [I, I+N]+([N] if derived else [])
            data, lp, bases, Q = self.two_vertex_data(QQ, matrices)
            for basis in bases.values():
                lp.set_max(lp[basis[0]], 0)
                lp.set_min(lp[basis[1]], 1)
            add_subspace_constraints(lp, data, ((1,),), ((2,),), budget=8,
                                     quiver=None if automatic else Q)
            from sage.numerical.mip import MIPSolverException
            try:
                lp.solve()
                feasible = True
            except MIPSolverException:
                self.assertEqual(str(lp.get_backend()._get_model().getStatus()), 'infeasible')
                feasible = False
            self.assertEqual(feasible, expected)


if __name__ == '__main__':
    unittest.main(verbosity=2)

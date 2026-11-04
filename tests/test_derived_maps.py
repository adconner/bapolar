"""Soundness and strictness checks for the isolated derived-map prototype."""
from itertools import product
import contextlib
import io
from pathlib import Path
from types import SimpleNamespace
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import DiGraph, GF, QQ, PolynomialRing, VectorSpace, identity_matrix, matrix
from audit.derived_maps import derive_maps, projective_key, supplement_stars


class DerivedMapTests(unittest.TestCase):
    def test_cancellation_detects_shared_chart_contradiction(self):
        for F in (QQ, GF(2), GF(3)):
            A = identity_matrix(F, 2)
            B = matrix(F, [[1, 1], [0, 1]])
            v, w = ((1,), ()), ((2,), ())
            Q = DiGraph(multiedges=True)
            Q.add_edges([(v, w, A), (v, w, B)])
            maps, stats = derive_maps(Q)
            self.assertEqual(len(maps), 1)
            self.assertEqual(projective_key(maps[0].matrix), projective_key(B-A))
            R = PolynomialRing(F, 'a,b,c,d')
            a, b, c, d = R.gens()
            data = SimpleNamespace(get_vss=lambda tm: {(): [a, b] if tm == (1,) else [c, d]})
            stars = supplement_stars(data, Q, maps, node_limit=None)
            values = {a: 0, b: 1, c: 0, d: 1}
            self.assertTrue(any(star.find_cut(values) is not None for star in stars))
            self.assertEqual(Q.num_edges(), 2)

    def test_composition_detects_incompatible_middle_subspaces(self):
        # The first arrow forces V=<e0+e1>, the second forces V<=<e1>.
        # Both lines have last pivot 1, but the product is the nonzero scalar.
        Q = DiGraph(multiedges=True)
        Q.add_edges([(0, 1, matrix(QQ, [[1], [1]])),
                     (1, 2, matrix(QQ, [[1, 0]]))])
        maps, _ = derive_maps(Q, selection='all')
        self.assertEqual(len(maps), 1)
        self.assertEqual((maps[0].source, maps[0].target), (0, 2))
        self.assertEqual(maps[0].matrix, matrix(QQ, [[1]]))

    def test_exact_provenance_and_all_small_field_compatible_subspaces(self):
        F = GF(3)
        Q = DiGraph(multiedges=True)
        A = matrix(F, [[1, 1], [0, 1]])
        B = matrix(F, [[1, 0], [1, 1]])
        Q.add_edges([(0, 1, A), (0, 1, B), (1, 2, A), (1, 2, B)])
        edges = sorted(Q.edges(sort=False), key=lambda e: (repr(e[0]), repr(e[1]), repr(e[2])))

        def reconstruct(provenance):
            kind, *parts = provenance
            if kind == 'arrow':
                return edges[parts[0]][2]
            if kind == 'product':
                return edges[parts[1]][2]*edges[parts[0]][2]
            left, right, ratio = parts
            return reconstruct(left)-ratio*reconstruct(right)

        maps, _ = derive_maps(Q, selection='all')
        self.assertTrue(maps)
        for arrow in maps:
            self.assertEqual(arrow.matrix, reconstruct(arrow.provenance))
        V = VectorSpace(F, 2)
        spaces = [U for d in range(3) for U in V.subspaces(d)]
        compatible = 0
        for Us in product(spaces, repeat=3):
            if not all((M*Us[v].basis_matrix().T).column_space().is_subspace(Us[w])
                       for v, w, M in edges):
                continue
            compatible += 1
            for arrow in maps:
                image = (arrow.matrix*Us[arrow.source].basis_matrix().T).column_space()
                self.assertTrue(image.is_subspace(Us[arrow.target]))
        self.assertGreater(compatible, 1)

    def test_caps_and_exact_projective_deduplication(self):
        Q = DiGraph(multiedges=True)
        I = identity_matrix(QQ, 2)
        Q.add_edges([(0, 1, I), (0, 1, 2*I),
                     (0, 1, matrix(QQ, [[1, 1], [0, 1]])), (1, 2, I)])
        maps, stats = derive_maps(Q, max_new=1, selection='all')
        self.assertEqual(len(maps), 1)
        self.assertEqual(maps[0].kind, 'combination')
        self.assertEqual(derive_maps(Q, max_new=0)[0], ())
        self.assertEqual(derive_maps(Q, max_products=0, max_pair_tests=0)[0], ())
        self.assertEqual(Q.num_edges(), 4)

    def test_actual_nonmonomial_core_loses_an_empty_chart_only(self):
        from audit.exact import ExactBinaryProgram
        from audit.support import load_code
        from audit.derived_maps import add_eager_supplements
        code, _ = load_code()
        R = PolynomialRing(QQ, 'x,y,z')
        x, y, z = R.gens()
        problem = code.BorderApolarity(((x+y)**3, (3,), matrix(QQ, 0, 3), []))
        x, y, z = problem.R0.gens()
        u = x-y
        core = code.JDat(problem, problem.R0.ideal(u*u-y*z, u*z, z*z))
        searched, checked = ((1,),), ((2,),)
        Q = core.get_quiver_representation(searched, checked)
        matrices = [M for _, _, M in Q.edges(sort=False)]
        self.assertEqual(sorted(tuple(M.list()) for M in matrices),
                         [(1, 0, 0, 1), (1, 1, 0, 1)])
        maps, _ = derive_maps(Q, products=False)
        self.assertEqual(len(maps), 1)
        stars = supplement_stars(core, Q, maps, node_limit=None)
        with contextlib.redirect_stdout(io.StringIO()):
            lp = core.get_linear_program(2, searched, checked, search_bound=code.oo)
            bp = ExactBinaryProgram(lp)
            for tm in searched+checked:
                basis = core.get_vss(tm)[()]
                bp.set_min(basis[1].lm(), 1)
            self.assertTrue(bp.feasible())
            add_eager_supplements(lp, stars, code.get_flag_inequalities2)
            bp = ExactBinaryProgram(lp)
            for tm in searched+checked:
                bp.set_min(core.get_vss(tm)[()][1].lm(), 1)
            self.assertFalse(bp.feasible())

            def add_cuts(lp):
                add_eager_supplements(lp, stars, code.get_flag_inequalities2)

            ordinary = list(problem.get_ideals_for_tm(2, searched, checked, mod=core))
            strengthened = list(problem.get_ideals_for_tm(
                2, searched, checked, mod=core, modify_lp=add_cuts))
        self.assertEqual(len(ordinary), 1)
        self.assertEqual(len(strengthened), 1)
        expected = problem.R0.ideal(z, u*u)
        self.assertEqual(ordinary[0], expected)
        self.assertEqual(strengthened[0], expected)
        self.assertEqual(problem.num_params(ordinary[0]), 0)
        self.assertEqual(problem.num_params(strengthened[0]), 0)


if __name__ == '__main__':
    unittest.main(verbosity=2)

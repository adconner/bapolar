"""Intrinsic traces can detect shared geometry missed by ALL local flag cuts."""
from itertools import product
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import DiGraph, GF, QQ, MixedIntegerLinearProgram, PolynomialRing, VectorSpace, matrix
from audit.exact import ExactBinaryProgram
from lazy_combinatorics import FlagCutOracle
from subspace_cuts import add_subspace_constraints


class IntrinsicStrictnessTests(unittest.TestCase):
    def test_shared_forced_lines_defeat_the_entire_local_flag_family(self):
        # X -> U, X -> V force both lines to <e2>. The maps U -> W,
        # V -> W then force W to contain e2 and e1+e2, contradicting dim W=1.
        for F in (QQ, GF(2), GF(3)):
            with self.subTest(field=F):
                R = PolynomialRing(F, 'x,u0,u1,v0,v1,w0,w1')
                keys = (R.gens()[:1], R.gens()[1:3], R.gens()[3:5], R.gens()[5:7])
                degrees = tuple((i+1,) for i in range(4))
                vertices = tuple((degree, ()) for degree in degrees)
                basis = {degree: {(): list(row)} for degree, row in zip(degrees, keys)}
                X, U, V, W = vertices
                Q = DiGraph(multiedges=True)
                column = matrix(F, [[0], [1]])
                Q.add_edges([(X, U, column), (X, V, column),
                             (U, W, matrix(F, [[1, 0], [0, 1]])),
                             (V, W, matrix(F, [[1, 1], [0, 1]]))])
                data = SimpleNamespace(ba=SimpleNamespace(F=F), get_vss=basis.__getitem__,
                                       get_quiver_representation=lambda *args: Q)
                values = {key: int(i == len(row)-1) for row in keys
                          for i, key in enumerate(row)}
                all_flags = FlagCutOracle(data, degrees, node_limit=None)
                self.assertEqual(all_flags(values), ())
                lp = MixedIntegerLinearProgram(solver='SCIP')
                lp.set_binary(lp.default_variable())
                for row in keys:
                    lp.add_constraint(lp.sum(lp[key] for key in row) == 1)
                add_subspace_constraints(lp, data, degrees, budget=16)
                program = ExactBinaryProgram(lp)
                for key, bit in values.items():
                    if bit:
                        program.set_min(key, 1)
                    else:
                        program.set_max(key, 0)
                self.assertFalse(program.feasible())
                if F.is_finite():
                    choices = [[VectorSpace(F, 1)]]+[
                        list(VectorSpace(F, 2).subspaces(1)) for _ in range(3)]
                    self.assertFalse(any(all(
                        (A*spaces[vertices.index(s)].basis_matrix().T).column_space().is_subspace(
                            spaces[vertices.index(t)]) for s, t, A in Q.edges(sort=False))
                        for spaces in product(*choices)))


if __name__ == '__main__':
    unittest.main()

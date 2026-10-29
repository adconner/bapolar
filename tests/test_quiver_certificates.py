"""Exact standalone decision certificates, checked against finite enumeration."""
from dataclasses import replace
from itertools import product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import GF, QQ, VectorSpace, identity_matrix, matrix

from audit.quiver_certificates import (
    diagonal_grading, propagate_bounds, verify_diagonal_grading,
)


def all_subspaces(field, n):
    ambient = VectorSpace(field, n)
    return {d: tuple(ambient.subspaces(d)) for d in range(n+1)}


def solutions(dimensions, arrows, requested, subspaces, lower=None, upper=None):
    """Brute-force oracle: enumerate ambient subspaces, not propagated bounds."""
    vertices = tuple(dimensions)
    for choices in product(*(subspaces[v][requested[v]] for v in vertices)):
        spaces = dict(zip(vertices, choices))
        if any(not L.is_subspace(spaces[v]) for v, L in (lower or {}).items()):
            continue
        if any(not spaces[v].is_subspace(H) for v, H in (upper or {}).items()):
            continue
        if all(all(A*row in spaces[t] for row in spaces[s].basis()) for s, t, A in arrows):
            yield spaces


def assert_witness(test, result, arrows, requested, lower=None, upper=None):
    test.assertIsNotNone(result.witness)
    test.assertTrue(all(U.dimension() == requested[v] for v, U in result.witness.items()))
    test.assertTrue(all(A*row in result.witness[t]
                        for s, t, A in arrows for row in result.witness[s].basis()))
    test.assertTrue(all(L.is_subspace(result.witness[v]) for v, L in (lower or {}).items()))
    test.assertTrue(all(result.witness[v].is_subspace(H) for v, H in (upper or {}).items()))


class BoundsCertificates(unittest.TestCase):
    def test_noncoordinate_residual_zero_gives_actual_witness(self):
        V = VectorSpace(QQ, 3)
        core = V.span([(1, 1, 0)])
        arrows = [("s", "t", matrix(QQ, [[0, 0, 1], [0, 0, 1], [0, 0, 0]]))]
        requested = {"s": 1, "t": 2}
        result = propagate_bounds({"s": 3, "t": 3}, arrows, requested, lower={"t": core})
        self.assertEqual(result.status, "feasible")
        self.assertTrue(result.residual_zero)
        self.assertEqual(result.lower["t"], core)
        self.assertEqual(result.upper["s"].dimension(), 3)
        assert_witness(self, result, arrows, requested, lower={"t": core})

    def test_pinning_noncoordinate_space_propagates_through_path(self):
        V = VectorSpace(QQ, 2)
        line = V.span([(1, 2)])
        arrows = [(0, 1, identity_matrix(QQ, 2)),
                  (1, 2, matrix(QQ, [[0, 1], [1, 0]]))]
        requested = {0: 1, 1: 1, 2: 1}
        result = propagate_bounds({0: 2, 1: 2, 2: 2}, arrows, requested, lower={0: line})
        self.assertEqual(result.status, "feasible")
        self.assertEqual(result.witness[2], V.span([(2, 1)]))
        self.assertLessEqual(result.updates, 12)
        assert_witness(self, result, arrows, requested, lower={0: line})

    def test_image_preimage_and_incompatible_bounds_reject(self):
        V = VectorSpace(QQ, 2)
        I = identity_matrix(QQ, 2)
        source_full = propagate_bounds({0: 2, 1: 2}, [(0, 1, I)], {0: 2, 1: 1})
        target_zero = propagate_bounds({0: 2, 1: 2}, [(0, 1, I)], {0: 1, 1: 0})
        bad_bounds = propagate_bounds({0: 2}, [], {0: 1},
                                     lower={0: V.span([(1, 1)])},
                                     upper={0: V.span([(1, 0)])})
        for result in (source_full, target_zero, bad_bounds):
            self.assertEqual(result.status, "infeasible")
            self.assertIsNotNone(result.obstruction)

    def test_unconstrained_nonzero_residual_is_unknown(self):
        result = propagate_bounds({0: 2, 1: 2}, [(0, 1, identity_matrix(QQ, 2))], {0: 1, 1: 1})
        self.assertEqual(result.status, "unknown")
        self.assertFalse(result.residual_zero)
        self.assertIsNone(result.witness)

    def test_exhaustive_binary_two_arrow_reference(self):
        F = GF(2)
        dimensions = {0: 2, 1: 2}
        subspaces = {v: all_subspaces(F, 2) for v in dimensions}
        matrices = [matrix(F, 2, 2, entries) for entries in product(F, repeat=4)]
        counts = {"feasible": 0, "infeasible": 0, "unknown": 0}
        for A, B in product(matrices, repeat=2):
            arrows = [(0, 1, A), (0, 1, B)]
            requested = {0: 1, 1: 1}
            result = propagate_bounds(dimensions, arrows, requested)
            exists = next(solutions(dimensions, arrows, requested, subspaces), None) is not None
            counts[result.status] += 1
            if result.status == "infeasible":
                self.assertFalse(exists)
            elif result.status == "feasible":
                self.assertTrue(exists)
                assert_witness(self, result, arrows, requested)
            self.assertLessEqual(result.updates, 8)
        self.assertGreater(counts["unknown"], 0)
        self.assertGreater(counts["feasible"], 0)

    def test_exhaustive_noncoordinate_bounds_reference(self):
        F = GF(2)
        V = VectorSpace(F, 2)
        dimensions = {0: 2, 1: 2}
        subspaces = {v: all_subspaces(F, 2) for v in dimensions}
        bounds = [(L, H) for d in subspaces[0] for L in subspaces[0][d]
                  for e in subspaces[0] for H in subspaces[0][e] if L.is_subspace(H)]
        arrows = [(0, 1, matrix(F, [[1, 1], [1, 0]])),
                  (1, 0, matrix(F, [[1, 0], [1, 1]]))]
        for source, target in product(bounds, repeat=2):
            lower, upper = {0: source[0], 1: target[0]}, {0: source[1], 1: target[1]}
            requested = {0: 1, 1: 1}
            result = propagate_bounds(dimensions, arrows, requested, lower=lower, upper=upper)
            exists = next(solutions(dimensions, arrows, requested, subspaces, lower, upper), None) is not None
            if result.status == "infeasible":
                self.assertFalse(exists)
            elif result.status == "feasible":
                self.assertTrue(exists)
                assert_witness(self, result, arrows, requested, lower, upper)
            self.assertLessEqual(result.updates, 8)
        self.assertEqual(len(bounds), 12)
        # Ensure the exhaustive bound list really included a noncoordinate line.
        self.assertIn((V.span([(1, 1)]), V), bounds)

    def test_input_validation_and_zero_dimensional_vertices(self):
        with self.assertRaises(ValueError):
            propagate_bounds({0: 2, 1: 1}, [(0, 1, matrix(QQ, 2, 1))], {0: 1, 1: 1})
        with self.assertRaises(ValueError):
            propagate_bounds({0: 2}, [], {0: 3})
        with self.assertRaises(ValueError):
            propagate_bounds({0: 2}, [], {})
        with self.assertRaises(ValueError):
            propagate_bounds({0: 2}, [], {0: 1}, lower={0: VectorSpace(QQ, 3)})
        result = propagate_bounds({0: 0, 1: 2}, [(0, 1, matrix(QQ, 2, 0))], {0: 0, 1: 1})
        self.assertEqual(result.status, "feasible")
        assert_witness(self, result, [(0, 1, matrix(QQ, 2, 0))], {0: 0, 1: 1})


class GradingCertificates(unittest.TestCase):
    def test_interval_decomposition_and_nilpotent_parallel_arrows(self):
        arrows = [(0, 1, matrix(QQ, [[1, 0], [0, 1], [0, 0]])),
                  (1, 2, matrix(QQ, [[0, 1, 0], [0, 0, 1]]))]
        result = diagonal_grading({0: 2, 1: 3, 2: 2}, arrows)
        self.assertTrue(result.certified)
        self.assertTrue(verify_diagonal_grading({0: 2, 1: 3, 2: 2}, arrows, result))
        parallel = [(0, 1, identity_matrix(QQ, 2)), (0, 1, matrix(QQ, [[0, 1], [0, 0]]))]
        result = diagonal_grading({0: 2, 1: 2}, parallel)
        self.assertTrue(result.certified)
        self.assertTrue(verify_diagonal_grading({0: 2, 1: 2}, parallel, result))
        self.assertFalse(verify_diagonal_grading({0: 2, 1: 2}, parallel,
                                               replace(result, arrow_degrees=(0, 0))))

    def test_monomial_arrows_alone_do_not_certify_existence(self):
        # I and swap have a common noncoordinate eigenline, but no coordinate
        # line pair.  Their simple diagonal arrow-rescaling grading must fail.
        V = VectorSpace(QQ, 2)
        line = V.span([(1, 1)])
        arrows = [(0, 1, identity_matrix(QQ, 2)), (0, 1, matrix(QQ, [[0, 1], [1, 0]]))]
        result = diagonal_grading({0: 2, 1: 2}, arrows)
        self.assertFalse(result.certified)
        self.assertTrue(all(A*row in line for _, _, A in arrows for row in line.basis()))

    def test_frozen_bounds_must_be_preserved(self):
        V = VectorSpace(QQ, 2)
        arrows = [(0, 1, identity_matrix(QQ, 2))]
        base = diagonal_grading({0: 2, 1: 2}, arrows)
        self.assertTrue(base.certified)
        self.assertFalse(diagonal_grading({0: 2, 1: 2}, arrows,
                                          lower={0: V.span([(1, 1)])}).certified)
        self.assertFalse(verify_diagonal_grading({0: 2, 1: 2}, arrows, base,
                                                lower={0: V.span([(1, 1)])}))
        self.assertTrue(diagonal_grading({0: 2, 1: 2}, arrows,
                                         upper={1: V.span([(1, 0)])}).certified)

    def test_exhaustive_certified_binary_supports_are_coordinate_exact(self):
        F = GF(2)
        dimensions = {0: 2, 1: 2}
        subspaces = {v: all_subspaces(F, 2) for v in dimensions}
        matrices = [matrix(QQ, 2, 2, entries) for entries in product((0, 1), repeat=4)]
        certified = 0
        for A, B in product(matrices, repeat=2):
            rational_arrows = [(0, 1, A), (0, 1, B)]
            result = diagonal_grading(dimensions, rational_arrows)
            if not result.certified:
                continue
            certified += 1
            self.assertTrue(verify_diagonal_grading(dimensions, rational_arrows, result))
            arrows = [(s, t, M.change_ring(F)) for s, t, M in rational_arrows]
            for dimensions_pair in product(range(3), repeat=2):
                requested = dict(zip((0, 1), dimensions_pair))
                all_solutions = list(solutions(dimensions, arrows, requested, subspaces))
                coordinate = [candidate for candidate in all_solutions
                              if all(all(V.gen(i) in U for i in U.basis_matrix().pivots())
                                     for v, U in candidate.items()
                                     for V in (VectorSpace(F, dimensions[v]),))]
                self.assertEqual(bool(all_solutions), bool(coordinate))
        self.assertGreater(certified, 0)
        self.assertLess(certified, 256)

    def test_empty_and_zero_dimensional_grading(self):
        self.assertTrue(diagonal_grading({}, []).certified)
        result = diagonal_grading({0: 0, 1: 1, 2: 2}, [])
        self.assertTrue(result.certified)
        self.assertEqual(result.weights[0], ())
        with self.assertRaises(ValueError):
            diagonal_grading({0: 1}, [(0, 0, matrix(GF(2), [[1]]))])


if __name__ == "__main__":
    unittest.main()

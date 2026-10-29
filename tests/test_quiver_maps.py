"""Parallel-span supplements carry exact certificates and preserve originals."""
import itertools
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import DiGraph, GF, QQ, identity_matrix, matrix
from quiver_maps import augmented_parallel_quiver, parallel_span_maps


class ParallelSpanTests(unittest.TestCase):
    def test_nilpotent_difference_is_exposed_without_replacing_arrows(self):
        A = identity_matrix(QQ, 2)
        N = matrix(QQ, [[0, 1], [0, 0]])
        Q = DiGraph(multiedges=True)
        Q.add_edges([('s', 't', A), ('s', 't', A+N)])
        augmented, stats = augmented_parallel_quiver(Q)
        self.assertEqual(Q.size(), 2)
        self.assertEqual(augmented.size(), 3)
        self.assertTrue(any(M == N for _, _, M in augmented.edges(sort=False)))
        self.assertEqual(stats['new_maps'], 1)

    def test_all_small_field_certificates_are_exact(self):
        F = GF(2)
        matrices = [matrix(F, 2, 2, entries)
                    for entries in itertools.product(F, repeat=4)]
        for A, B in itertools.product(matrices, repeat=2):
            Q = DiGraph(multiedges=True)
            Q.add_edges([(0, 1, A), (0, 1, B)])
            edges = Q.edges(sort=False)
            extra, _ = parallel_span_maps(Q)
            for source, target, M, certificate in extra:
                expected = matrix(F, 2, 2)
                for index, coefficient in certificate:
                    v, w, original = edges[index]
                    self.assertEqual((v, w), (source, target))
                    expected += coefficient*original
                self.assertEqual(M, expected)

    def test_budget_only_omits_maps(self):
        Q = DiGraph(multiedges=True)
        A = identity_matrix(QQ, 2)
        N = matrix(QQ, [[0, 1], [0, 0]])
        Q.add_edges([(0, 1, A), (0, 1, A+N), (1, 2, A), (1, 2, A+N)])
        none, _ = parallel_span_maps(Q, 0)
        one, _ = parallel_span_maps(Q, 1)
        all_maps, _ = parallel_span_maps(Q, 16)
        self.assertEqual(none, [])
        self.assertEqual(len(one), 1)
        self.assertEqual(len(all_maps), 2)
        self.assertEqual(one[0], all_maps[0])


if __name__ == '__main__':
    unittest.main()

"""Sound, budgeted flag separation and comparison with exhaustive fillings."""
import itertools
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import *
from audit.support import load_code
from lazy_flag_cuts import FlagStar

code, _ = load_code()


def flag_graph(blocks):
    edges, offset = [], 0
    for size in blocks:
        edges.extend((offset+i, offset+i+1) for i in range(size-1))
        offset += size
    return DiGraph([range(offset), edges], format='vertices_and_edges')


class LazyFlagSeparationTests(unittest.TestCase):
    def test_exact_small_separation_matches_all_exhaustive_inequalities(self):
        checked = 0
        for field, nr, blocks in ((GF(2), 2, (2,)), (GF(2), 2, (1, 1)),
                                  (GF(2), 2, (2, 1)), (GF(3), 1, (1, 1))):
            nc = sum(blocks)
            graph = flag_graph(blocks)
            for entries in itertools.product(field, repeat=nr*nc):
                M = matrix(field, nr, nc, entries)
                inequalities = list(code.get_flag_inequalities2(M, graph))
                star = FlagStar(M, blocks, range(nc), range(nc, nc+nr), node_limit=None)
                for bits in itertools.product((0, 1), repeat=nc+nr):
                    wanted = any(sum(bits[j] for j in cols) > sum(bits[nc+i] for i in rows)
                                 for rows, cols in inequalities)
                    cut = star.find_cut(dict(enumerate(bits)))
                    self.assertEqual(cut is not None, wanted, (M, blocks, bits))
                    if cut is not None:
                        self.assertGreater(sum(c*bits[key] for key, c in cut), 0)
                    checked += 1
        self.assertEqual(checked, 2632)

    def test_dual_convention_matches_outgoing_inequalities(self):
        graph = flag_graph((2,))
        for entries in itertools.product(GF(2), repeat=4):
            M = matrix(GF(2), 2, 2, entries).T[::-1, ::-1]
            inequalities = list(code.get_flag_inequalities2(M, graph))
            star = FlagStar(M, (2,), ('t1', 't0'), ('s1', 's0'), dual=True, node_limit=None)
            for bits in itertools.product((0, 1), repeat=4):
                values = dict(zip(('s0', 's1', 't0', 't1'), bits))
                wanted = any(sum(bits[1-i] for i in rows) > sum(bits[3-j] for j in cols)
                             for rows, cols in inequalities)
                cut = star.find_cut(values)
                self.assertEqual(cut is not None, wanted, (M, values))
                if cut is not None:
                    self.assertGreater(sum(c*values[key] for key, c in cut), 0)

    def test_vandermonde_finds_omitted_five_column_cut_with_six_nodes(self):
        M = matrix(QQ, 5, 10, lambda i, j: (j+1)**i)
        star = FlagStar(M, [1]*10, range(10), range(10, 15))
        values = {i: int(i < 5) for i in range(10)}
        values.update({10+i: int(i > 0) for i in range(5)})
        cut = star.find_cut(values)
        self.assertIsNotNone(cut)
        self.assertEqual(sum(c*values[key] for key, c in cut), 1)
        self.assertEqual(star.last_stats['nodes'], 6)
        self.assertEqual(star.last_stats['rank_updates'], 5)

    def test_no_cut_does_not_claim_shared_chart_compatibility(self):
        A = identity_matrix(QQ, 2)
        B = matrix(QQ, [[1, 1], [0, 1]])
        values = {'s0': 0, 's1': 1, 't0': 0, 't1': 1}
        for arrows, expected in (([A, B], False), ([A, B, B-A], True)):
            star = FlagStar(block_matrix([arrows]), [2]*len(arrows),
                            ('s0', 's1')*len(arrows), ('t0', 't1'))
            cut = star.find_cut(values)
            self.assertEqual(cut is not None, expected)

    def test_node_budget_limits_work_without_rejecting_candidate(self):
        M = matrix(QQ, 5, 10, lambda i, j: (j+1)**i)
        star = FlagStar(M, [1]*10, range(10), range(10, 15), node_limit=2)
        values = {i: int(i < 5) for i in range(10)}
        values.update({10+i: int(i > 0) for i in range(5)})
        self.assertIsNone(star.find_cut(values))
        self.assertEqual(star.last_stats['budget_hits'], 1)
        self.assertLessEqual(star.last_stats['rank_updates'], 2)

    def test_coordinate_witness_skips_elimination(self):
        M = matrix(QQ, [[1, 0], [0, 1]])
        star = FlagStar(M, [2], ('s0', 's1'), ('t0', 't1'))
        self.assertIsNone(star.find_cut({'s0': 0, 's1': 1, 't0': 0, 't1': 1}))
        self.assertEqual(star.last_stats['coordinate_witness_skips'], 1)
        self.assertEqual(star.last_stats.get('rank_updates', 0), 0)

    def test_branching_recovers_a_cut_after_the_first_greedy_path(self):
        M = matrix(GF(3), [[1, 1, 2, 0, 1, 0], [0, 1, 0, 0, 0, 0],
                           [1, 2, 1, 1, 1, 2]])
        values = dict(enumerate([0, 1, 0, 0, 1, 0, 0, 1, 0]))
        first = FlagStar(M, (3, 3), range(6), range(6, 9), node_limit=4)
        self.assertIsNone(first.find_cut(values))
        branch = FlagStar(M, (3, 3), range(6), range(6, 9))
        cut = branch.find_cut(values)
        self.assertIsNotNone(cut)
        self.assertGreater(branch.last_stats['nodes'], 4)

    def test_repeated_no_cut_pattern_reuses_budgeted_result(self):
        A = identity_matrix(QQ, 2)
        B = matrix(QQ, [[1, 1], [0, 1]])
        star = FlagStar(block_matrix([[A, B]]), (2, 2),
                        ('s0', 's1', 's0', 's1'), ('t0', 't1'))
        values = {'s0': 0, 's1': 1, 't0': 0, 't1': 1}
        self.assertIsNone(star.find_cut(values))
        self.assertGreater(star.last_stats['rank_updates'], 0)
        self.assertIsNone(star.find_cut(values))
        self.assertEqual(star.last_stats['cache_hits'], 1)
        self.assertEqual(star.last_stats['rank_updates'], 0)


if __name__ == '__main__':
    unittest.main(verbosity=2)

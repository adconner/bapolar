"""Independent finite-dimensional oracles for ordinary flag constraints.

Finite-field enumeration below checks soundness, not existence over an
algebraic closure. The strictness examples instead use exact rank and a unit
chart ideal, so their impossibility holds over every field extension.
"""
import itertools
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import *
from audit.support import load_code

code, _ = load_code()


def flag_graph(blocks):
    edges, offset = [], 0
    for size in blocks:
        edges.extend((offset+i, offset+i+1) for i in range(size-1))
        offset += size
    return DiGraph([range(offset), edges], format='vertices_and_edges')


def subspaces(F, dimension):
    V = VectorSpace(F, dimension)
    return [U for d in range(dimension+1) for U in V.subspaces(d)]


def last_pivots(U):
    """Jumps in dim(U intersection span(e_0,...,e_i))."""
    n = U.degree()
    return {n-1-j for j in U.basis_matrix()[:, ::-1].pivots()}


def block_subspaces(F, blocks):
    n = sum(blocks)
    for spaces in itertools.product(*(subspaces(F, size) for size in blocks)):
        rows, pivots, offset = [], set(), 0
        for size, U in zip(blocks, spaces):
            rows.extend([F.zero()]*offset+list(row)+[F.zero()]*(n-offset-size)
                        for row in U.basis_matrix())
            pivots.update(offset+j for j in last_pivots(U))
            offset += size
        yield matrix(F, len(rows), n, rows), pivots


def passes(inequalities, source_pivots, target_pivots):
    return all(len(source_pivots.intersection(cols)) <=
               len(target_pivots.intersection(rows))
               for rows, cols in inequalities)


def arrow_constraints_pass(arrows, source_pivots, target_pivots):
    """Both ordinary incoming/outgoing assemblies, separate flag per arrow."""
    target_size, source_size = arrows[0].dimensions()
    incoming = block_matrix([arrows])
    graph = flag_graph([source_size]*len(arrows))
    for rows, cols in code.get_flag_inequalities2(incoming, graph):
        if sum(j % source_size in source_pivots for j in cols) > sum(
                i in target_pivots for i in rows):
            return False
    outgoing = block_matrix([[A.T[::-1, ::-1] for A in arrows]])
    graph = flag_graph([target_size]*len(arrows))
    for rows, cols in code.get_flag_inequalities2(outgoing, graph):
        if sum(source_size-1-i in source_pivots for i in rows) > sum(
                target_size-1-j % target_size in target_pivots for j in cols):
            return False
    return True


class OrdinaryFlagFoundation(unittest.TestCase):
    def test_fillings_equal_greedy_bases_of_all_linear_extensions(self):
        """An oracle independent of the recursive elimination/skip algorithm."""
        set_random_seed(10429)
        for F in (GF(2), GF(3)):
            for sample in range(12):
                n = 4
                M = random_matrix(F, 2+sample % 2, n)
                edges = [(i, j) for i in range(n) for j in range(i+1, n)
                         if randint(0, 2) == 0]
                graph = DiGraph([range(n), edges], format='vertices_and_edges')
                bases = set()
                for order in itertools.permutations(range(n)):
                    positions = {v: i for i, v in enumerate(order)}
                    if any(positions[a] >= positions[b] for a, b in edges):
                        continue
                    chosen, rank = [], 0
                    for j in order:
                        next_rank = M[:, chosen+[j]].rank()
                        if next_rank > rank:
                            chosen.append(j)
                            rank = next_rank
                    bases.add(frozenset(chosen))
                for costs, bound in (([0]*n, 0), ([0, 1, 2, 1], 2)):
                    expected = {B for B in bases if sum(costs[j] for j in B) <= bound}
                    actual = list(code.get_fillings(M, graph, costs, bound))
                    self.assertEqual({frozenset(B) for B in actual}, expected)
                    self.assertEqual(len(actual), len({frozenset(B) for B in actual}))

    def test_all_small_field_maps_preserve_actual_filtered_inclusions(self):
        cases = [(GF(2), 2, (2,)), (GF(2), 2, (2, 1)),
                 (GF(2), 3, (1, 1)), (GF(3), 2, (2,)),
                 (GF(3), 1, (1, 1))]
        checked = 0
        for F, target_size, blocks in cases:
            source_size = sum(blocks)
            graph = flag_graph(blocks)
            sources = list(block_subspaces(F, blocks))
            targets = [(W, last_pivots(W)) for W in subspaces(F, target_size)]
            for entries in itertools.product(F, repeat=target_size*source_size):
                M = matrix(F, target_size, source_size, entries)
                inequalities = list(code.get_flag_inequalities2(M, graph))
                for B, source_pivots in sources:
                    image = (M*B.T).column_space()
                    for W, target_pivots in targets:
                        if image.is_subspace(W):
                            self.assertTrue(passes(inequalities, source_pivots,
                                                   target_pivots),
                                            (M, B, W, inequalities))
                            checked += 1
        self.assertGreater(checked, 1000)

    def test_zero_maps_and_degenerate_shapes(self):
        for target_size, source_size in ((0, 0), (0, 3), (3, 0), (2, 3)):
            M = matrix(QQ, target_size, source_size)
            graph = flag_graph([source_size])
            inequalities = list(code.get_flag_inequalities2(M, graph))
            self.assertTrue(inequalities)
            for source in Subsets(range(source_size)):
                for target in Subsets(range(target_size)):
                    self.assertTrue(passes(inequalities, set(source), set(target)))
            self.assertEqual(list(code.get_fillings(M, graph)), [[]])

    def test_default_search_bound_misses_a_five_column_rank_obstruction(self):
        # With 10 columns the assembly's search_bound=500 selects size<=4.
        self.assertEqual(sum(binomial(10, k) for k in range(5)), 386)
        self.assertGreater(sum(binomial(10, k) for k in range(6)), 500)
        M = matrix(QQ, 5, 10, lambda i, j: (j+1)**i)
        graph = flag_graph([1]*10)
        source, target = set(range(5)), set(range(1, 5))
        bounded = list(code.get_flag_inequalities2(M, graph, relation_size_bound=4))
        unrestricted = list(code.get_flag_inequalities2(M, graph))
        self.assertTrue(passes(bounded, source, target))
        self.assertFalse(passes(unrestricted, source, target))
        # These five fixed image lines span dimension 5, whereas W has dim 4.
        self.assertEqual(M[:, :5].rank(), 5)

    def test_unrestricted_flag_constraints_miss_common_chart_compatibility(self):
        A = identity_matrix(QQ, 2)
        B = matrix(QQ, [[1, 1], [0, 1]])
        source = target = {1}
        self.assertTrue(arrow_constraints_pass([A, B], source, target))
        # U=span((u,1)), W=span((v,1)). A(U)<=W gives u=v;
        # B(U)<=W gives u+1=v. This chart is empty over every extension field.
        R = PolynomialRing(QQ, 'u,v')
        u, v = R.gens()
        equations = R.ideal(u-v, u+1-v)
        self.assertEqual(list(equations.groebner_basis(algorithm='libsingular:std')),
                         [R.one()])
        # The span of the arrows contains B-A=E12, whose flag inequality
        # detects this empty chart. The LP strength depends on chosen arrows.
        self.assertFalse(arrow_constraints_pass([A, B, B-A], source, target))


if __name__ == '__main__':
    unittest.main(verbosity=2)

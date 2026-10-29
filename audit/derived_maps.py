"""Bounded experimental supplements to ordinary quiver flag constraints.

This is an audit prototype, not an enabled search option.  All original maps
and stars must be retained unchanged.  In particular, appending maps to an
eager star can lower its automatic relation-size bound and lose old cuts.

Products use two ORIGINAL arrows.  Combinations use two maps with identical
ordered endpoints, from the original arrows or those products.  Cancellation
coefficients come from overlapping nonzero entries; no random coefficients or
field extensions are used.  The caps and novelty tests only omit valid maps.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
from time import perf_counter

from sage.all import DiGraph, block_matrix


def projective_key(M):
    """Exact scalar-invariant key; zero maps have no key."""
    entries = tuple(M.list())
    first = next((c for c in entries if c), None)
    if first is None:
        return None
    return M.dimensions(), tuple(c/first for c in entries)


def _space_key(M):
    return (tuple(map(tuple, M.column_space().basis_matrix().rows())),
            tuple(map(tuple, M.right_kernel().basis_matrix().rows())))


@dataclass(frozen=True)
class DerivedMap:
    source: object
    target: object
    matrix: object
    kind: str
    provenance: tuple
    score: tuple


def derive_maps(Q, *, max_new=64, max_per_pair=2, max_per_vertex=8,
                max_products=8192, max_pair_tests=4096, products=True,
                combinations=True, selection='cancellation'):
    """Return ``(maps, statistics)`` with exact, globally implied maps.

    ``selection='cancellation'`` adds support/rank-improving combinations and
    products losing rank across the middle vertex. ``selection='all'`` also
    permits other products, preferring small matrices.  Existing full image
    and kernel pairs are skipped, a heuristic rather than an equivalence of
    flag relaxations.  This prototype deliberately does not close under its
    own newly selected arrows.
    """
    if selection not in ('cancellation', 'all'):
        raise ValueError('unknown selection policy')
    limits = (max_new, max_per_pair, max_per_vertex, max_products, max_pair_tests)
    if any(int(n) != n or n < 0 for n in limits):
        raise ValueError('all map caps must be nonnegative integers')
    started = perf_counter()
    stats = Counter()
    edges = sorted(Q.edges(sort=False), key=lambda e: (repr(e[0]), repr(e[1]), repr(e[2])))
    groups, incoming, outgoing = defaultdict(list), defaultdict(list), defaultdict(list)
    original_keys = defaultdict(set)
    for index, (v, w, M) in enumerate(edges):
        if not M.base_ring().is_field() or not M.base_ring().is_exact():
            raise ValueError('derived maps require an exact coefficient field')
        key = projective_key(M)
        if key is None:
            continue
        original_keys[v, w].add(key)
        groups[v, w].append((M, ('arrow', index)))
        incoming[w].append((v, M, index))
        outgoing[v].append((w, M, index))
    stats['original_maps'] = len(edges)
    candidates, candidate_keys = [], set()

    def add(v, w, M, kind, provenance, benefit):
        key = projective_key(M)
        if key is None:
            stats['zero_maps'] += 1
            return
        fullkey = (v, w, key)
        if key in original_keys[v, w] or fullkey in candidate_keys:
            stats['duplicate_maps'] += 1
            return
        candidate_keys.add(fullkey)
        nnz = sum(bool(c) for c in M.list())
        score = (-int(benefit), M.nrows()*M.ncols(), nnz, repr(v), repr(w), repr(key))
        candidates.append(DerivedMap(v, w, M, kind, provenance, score))

    product_stop = False
    if products:
        for middle in sorted(Q.vertices(sort=False), key=repr):
            for v, A, ia in incoming[middle]:
                for w, B, ib in outgoing[middle]:
                    if stats['products_tested'] >= max_products:
                        stats['product_cap_hit'] = 1
                        product_stop = True
                        break
                    stats['products_tested'] += 1
                    M = B*A
                    key = projective_key(M)
                    if key is None:
                        stats['zero_products'] += 1
                        continue
                    provenance = ('product', ia, ib)
                    if all(projective_key(N) != key for N, _ in groups[v, w]):
                        groups[v, w].append((M, provenance))
                    rank_drop = M.rank() < min(A.rank(), B.rank())
                    if selection == 'all' or rank_drop:
                        add(v, w, M, 'product', provenance, 1 if rank_drop else 0)
                if product_stop:
                    break
            if product_stop:
                break

    pair_stop = False
    if combinations:
        for (v, w), maps in sorted(groups.items(), key=lambda e: repr(e[0])):
            for (A, pa), (B, pb) in combinations_of_two(maps):
                if stats['pairs_tested'] >= max_pair_tests:
                    stats['pair_cap_hit'] = 1
                    pair_stop = True
                    break
                stats['pairs_tested'] += 1
                ratios = sorted({a/b for a, b in zip(A.list(), B.list()) if a and b}, key=repr)
                for ratio in ratios:
                    M = A-ratio*B
                    if M.is_zero():
                        continue
                    support_drop = sum(bool(c) for c in M.list()) < min(
                        sum(bool(c) for c in A.list()), sum(bool(c) for c in B.list()))
                    rank_drop = M.rank() < min(A.rank(), B.rank())
                    if support_drop or rank_drop:
                        add(v, w, M, 'combination', ('combination', pa, pb, ratio),
                            3 if rank_drop else 2)
            if pair_stop:
                break

    seen_spaces = defaultdict(set)
    for v, w, M in edges:
        seen_spaces[v, w].add(_space_key(M))
    selected, pair_counts, source_counts, target_counts = [], Counter(), Counter(), Counter()
    for candidate in sorted(candidates, key=lambda a: a.score):
        if len(selected) >= max_new:
            stats['selection_cap_hit'] = 1
            break
        v, w, M = candidate.source, candidate.target, candidate.matrix
        if pair_counts[v, w] >= max_per_pair or max(source_counts[v], target_counts[w]) >= max_per_vertex:
            stats['local_cap_skips'] += 1
            continue
        spaces = _space_key(M)
        if spaces in seen_spaces[v, w]:
            stats['unchanged_image_kernel_skips'] += 1
            continue
        seen_spaces[v, w].add(spaces)
        pair_counts[v, w] += 1
        source_counts[v] += 1
        target_counts[w] += 1
        selected.append(candidate)
        stats['selected_'+candidate.kind] += 1
    stats['candidates'] = len(candidates)
    stats['selected'] = len(selected)
    stats['seconds'] = perf_counter()-started
    return tuple(selected), dict(stats)


# Keep the public boolean keyword ``combinations`` convenient without shadowing
# itertools.combinations inside the implementation.
def combinations_of_two(items):
    return combinations(items, 2)


def supplement_stars(data, Q, maps, *, node_limit=64, originals=True):
    """Small independent stars, one per ordered pair with new maps.

    Original parallel arrows may participate in this extra star, but their
    ordinary full stars are always constructed separately by the caller.
    """
    from lazy_flag_cuts import FlagStar
    groups = defaultdict(list)
    for arrow in maps:
        groups[arrow.source, arrow.target].append(arrow.matrix)
    stars = []
    for (v, w), matrices in sorted(groups.items(), key=lambda e: repr(e[0])):
        if originals:
            matrices = [M for a, b, M in Q.edges(sort=False) if a == v and b == w]+matrices
        M = block_matrix([matrices])
        source = [p.lm() for p in data.get_vss(v[0])[v[1]]]
        target = [p.lm() for p in data.get_vss(w[0])[w[1]]]
        stars.append(FlagStar(M, [len(source)]*len(matrices), source*len(matrices), target,
                              node_limit=node_limit))
        Mt = block_matrix([[A.T[::-1, ::-1] for A in matrices]])
        stars.append(FlagStar(Mt, [len(target)]*len(matrices), target[::-1]*len(matrices),
                              source[::-1], dual=True, node_limit=node_limit))
    return tuple(stars)


def add_eager_supplements(lp, stars, inequality_iterator, *, relation_bound=4):
    """Add exact cuts from supplemental stars without rebuilding old stars."""
    seen, added = set(), 0
    for star in stars:
        g = DiGraph()
        for chain in star.chains[:-1] if star.nrows else star.chains:
            g.add_vertices(chain)
            g.add_edges(zip(chain, chain[1:]))
        for rows, cols in inequality_iterator(star.M, g, relation_size_bound=relation_bound):
            coefficients = Counter()
            sign = -1 if star.dual else 1
            for j in cols:
                coefficients[star.column_keys[j]] += sign
            for i in rows:
                coefficients[star.row_keys[i]] -= sign
            cut = tuple(sorted(((key, c) for key, c in coefficients.items() if c),
                               key=lambda e: repr(e[0])))
            if not cut or cut in seen:
                continue
            seen.add(cut)
            lp.add_constraint(lp.sum(c*lp[key] for key, c in cut) <= 0)
            added += 1
    return added

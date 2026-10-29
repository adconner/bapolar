"""Cheap exact supplements from the spans of parallel quiver maps.

Changing the spanning maps preserves actual subrepresentations but need not
preserve a bounded flag relaxation. Callers retain their original stars and
use these extra arrows only for additional necessary constraints.
"""
from collections import Counter, defaultdict
from copy import copy
from time import perf_counter

from sage.all import DiGraph, identity_matrix, matrix


def _projective_key(A):
    entries = tuple(A.list())
    first = next((c for c in entries if c), None)
    return None if first is None else tuple(c/first for c in entries)


def parallel_span_maps(Q, max_new=16):
    """Return new arrows with exact linear-combination certificates.

    Each result is ``(source, target, matrix, certificate)``. A certificate is
    a tuple of ``(original_edge_index, coefficient)`` pairs, where edge indices
    refer to ``Q.edges(sort=False)``. Caps omit maps and never replace inputs.
    """
    if int(max_new) != max_new or max_new < 0:
        raise ValueError('map budget must be a nonnegative integer')
    started = perf_counter()
    stats = Counter()
    groups = defaultdict(list)
    for index, (v, w, A) in enumerate(Q.edges(sort=False)):
        groups[v, w].append((index, A))
    candidates = []
    group_limit = max(8, 8*int(max_new))
    for (v, w), arrows in sorted(groups.items(), key=lambda item: repr(item[0])):
        if len(arrows) < 2:
            continue
        if not max_new or stats['groups_processed'] >= group_limit:
            stats['group_budget_skips'] += 1
            continue
        stats['groups_processed'] += 1
        A = arrows[0][1]
        F, (nr, nc) = A.base_ring(), A.dimensions()
        if not F.is_field() or not F.is_exact():
            raise ValueError('parallel-map supplements require an exact field')
        if any(M.dimensions() != (nr, nc) or M.base_ring() != F for _, M in arrows):
            raise ValueError('parallel maps must have identical source and target spaces')
        original = {_projective_key(M) for _, M in arrows}
        rows = matrix(F, [M.list() for _, M in arrows])
        reduced = rows.augment(identity_matrix(F, len(arrows))).echelon_form()
        for row in reduced:
            M = matrix(F, nr, nc, row[:nr*nc])
            key = _projective_key(M)
            if key is None or key in original:
                continue
            original.add(key)
            certificate = tuple((index, c) for (index, _), c in
                                zip(arrows, row[nr*nc:]) if c)
            score = (M.rank(), sum(bool(c) for c in M.list()), nr*nc,
                     repr(v), repr(w), repr(key))
            candidates.append((score, (v, w, M, certificate)))
    candidates.sort(key=lambda item: item[0])
    result = [item for _, item in candidates[:int(max_new)]]
    stats['candidates'] = len(candidates)
    stats['new_maps'] = len(result)
    stats['seconds'] = perf_counter()-started
    return result, dict(stats)


def augmented_parallel_quiver(Q, max_new=16):
    """Copy the original quiver and append a bounded parallel-span basis."""
    extra, stats = parallel_span_maps(Q, max_new)
    if not extra:
        return Q, stats
    augmented = DiGraph(multiedges=True, loops=True)
    augmented.add_vertices(Q.vertices(sort=False))
    augmented.add_edges(Q.edges(sort=False))
    augmented.add_edges((v, w, copy(A)) for v, w, A, _ in extra)
    return augmented, stats

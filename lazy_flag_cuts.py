"""Budgeted separation of ordinary flag inequalities by compatible greedy bases.

Matrices and key orders are supplied in the incoming convention. For an
outgoing star the caller first transposes/reverses its arrow blocks and keys,
as in the ordinary eager construction, then passes ``dual=True``. In that case
the separator complements the candidate bits and reverses the final cut.

A returned cut is exact. ``None`` only means that this bounded search found no
cut; it is never a certificate that the subspace/ideal problem is feasible.
"""
from collections import Counter
from copy import copy
from time import perf_counter

from sage.all import block_matrix, identity_matrix


class FlagStar:
    def __init__(self, M, blocksizes, column_keys, row_keys, dual=False,
                 node_limit=64):
        self.M = copy(M)
        self.blocksizes = tuple(int(n) for n in blocksizes)
        self.column_keys = tuple(column_keys)
        self.row_keys = tuple(row_keys)
        self.dual = bool(dual)
        self.node_limit = node_limit
        self.nrows, self.ncols = M.nrows(), M.ncols()
        if any(n <= 0 for n in self.blocksizes) or sum(self.blocksizes) != self.ncols:
            raise ValueError('blocksizes must partition the source columns into nonempty flags')
        if len(self.column_keys) != self.ncols or len(self.row_keys) != self.nrows:
            raise ValueError('one key is required per source column and target row')
        if node_limit is not None and (int(node_limit) != node_limit or node_limit < 0):
            raise ValueError('node_limit must be a nonnegative integer or None')
        if not M.base_ring().is_field() or not M.base_ring().is_exact():
            raise ValueError('flag separation requires an exact coefficient field')
        self.chains = []
        offset = 0
        for size in self.blocksizes:
            self.chains.append(tuple(range(offset, offset+size)))
            offset += size
        if self.nrows:
            self.chains.append(tuple(range(self.ncols, self.ncols+self.nrows)))
        self.chains = tuple(self.chains)
        self.augmented = block_matrix([[self.M, identity_matrix(M.base_ring(), self.nrows)]])
        self.column_supports = tuple(sum(1 << i for i, c in enumerate(M.column(j)) if c)
                                     for j in range(self.ncols))
        self.stats = Counter()
        self.last_stats = {}
        self._pattern_cache = {}

    def find_cut(self, values):
        """Return canonical ``((key, coefficient), ...)`` for sum <= 0.

        The default node budget makes this a heuristic separator. Setting the
        constructor's ``node_limit=None`` exhausts compatible greedy bases and
        is intended for small validation problems, not solver callbacks.
        """
        started = perf_counter()
        stats = Counter(calls=1, nodes=0, rank_updates=0, budget_hits=0,
                        coordinate_witness_skips=0, dependent_columns=0,
                        memo_hits=0, bound_prunes=0, cuts=0, cache_hits=0)
        weights = []
        for key in self.column_keys+self.row_keys:
            value = values[key]
            bit = int(round(value))
            if bit not in (0, 1) or abs(value-bit) > 1e-6:
                raise ValueError('the flag separator requires a binary candidate')
            weights.append(1-bit if self.dual else bit)
        threshold = sum(weights[self.ncols:])
        pattern = (self.node_limit, sum(bit << i for i, bit in enumerate(weights)))

        def finish(cut, exhausted):
            stats['seconds'] = perf_counter()-started
            stats['search_exhausted'] = int(exhausted)
            if cut is not None:
                stats['cuts'] += 1
            self.last_stats = dict(stats)
            self.stats.update(stats)
            if pattern not in self._pattern_cache and len(self._pattern_cache) >= 128:
                self._pattern_cache.pop(next(iter(self._pattern_cache)))
            self._pattern_cache[pattern] = (cut, exhausted)
            return cut

        if pattern in self._pattern_cache:
            cut, exhausted = self._pattern_cache[pattern]
            stats['cache_hits'] += 1
            return finish(cut, exhausted)

        # This assignment has a coordinate-subspace witness, so no valid flag
        # inequality can be violated. The bitmask test avoids any elimination.
        missing_rows = sum(1 << i for i, bit in enumerate(weights[self.ncols:]) if not bit)
        if not any(weights[j] and (support & missing_rows)
                   for j, support in enumerate(self.column_supports)):
            stats['coordinate_witness_skips'] += 1
            return finish(None, True)

        def advance_zero_columns(residual, positions):
            positions = list(positions)
            for k, chain in enumerate(self.chains):
                while positions[k] < len(chain) and residual.column(chain[positions[k]]).is_zero():
                    positions[k] += 1
                    stats['dependent_columns'] += 1
            return tuple(positions)

        def priority(chain_index, positions):
            chain = self.chains[chain_index]
            position = positions[chain_index]
            j = chain[position]
            remaining = [weights[k] for k in chain[position:]]
            selected = sum(remaining)
            distance = next((i for i, bit in enumerate(remaining) if bit), len(remaining))
            return (-weights[j], distance, -selected, j)

        def insert(residual, j):
            column = residual.column(j)
            pivot = next(i for i, c in enumerate(column) if c)
            stats['rank_updates'] += 1
            return residual-(column/column[pivot]).column()*residual.row(pivot).row()

        def complete(residual, positions, selected):
            selected = list(selected)
            while len(selected) < self.nrows:
                positions = advance_zero_columns(residual, positions)
                available = [k for k, chain in enumerate(self.chains) if positions[k] < len(chain)]
                if not available:
                    raise RuntimeError('the appended identity failed to complete a basis')
                k = min(available, key=lambda k: priority(k, positions))
                j = self.chains[k][positions[k]]
                selected.append(j)
                residual = insert(residual, j)
                positions = list(positions)
                positions[k] += 1
                positions = tuple(positions)
            return selected

        def canonical_cut(selected):
            identity_rows = {j-self.ncols for j in selected if j >= self.ncols}
            coefficients = Counter()
            sign = -1 if self.dual else 1
            for j in selected:
                if j < self.ncols:
                    coefficients[self.column_keys[j]] += sign
            for i, key in enumerate(self.row_keys):
                if i not in identity_rows:
                    coefficients[key] -= sign
            cut = tuple(sorted(((key, int(c)) for key, c in coefficients.items() if c),
                               key=lambda item: repr(item[0])))
            # Every chosen column is independent when its flag becomes
            # available, so the completed list is an actual compatible basis.
            if sum(c*values[key] for key, c in cut) <= 1e-6:
                raise RuntimeError('the proposed flag cut is not violated')
            return cut

        visited = set()
        stack = [(self.augmented, (0,)*len(self.chains), (), 0, None)]
        while stack:
            if self.node_limit is not None and stats['nodes'] >= self.node_limit:
                stats['budget_hits'] += 1
                return finish(None, False)
            residual, positions, selected, score, pending_column = stack.pop()
            stats['nodes'] += 1
            if pending_column is not None:
                residual = insert(residual, pending_column)
            positions = advance_zero_columns(residual, positions)
            state = (positions, frozenset(selected))
            if state in visited:
                stats['memo_hits'] += 1
                continue
            visited.add(state)
            if score > threshold:
                return finish(canonical_cut(complete(residual, positions, selected)), False)
            remaining_ones = sum(weights[j] for chain, position in zip(self.chains, positions)
                                 for j in chain[position:])
            if score+min(self.nrows-len(selected), remaining_ones) <= threshold:
                stats['bound_prunes'] += 1
                continue
            available = [k for k, chain in enumerate(self.chains) if positions[k] < len(chain)]
            # Stack order follows the selected-first greedy path. Other paths
            # are tried only while the shared node budget remains available.
            available.sort(key=lambda k: priority(k, positions), reverse=True)
            for k in available:
                j = self.chains[k][positions[k]]
                updated = list(positions)
                updated[k] += 1
                # Defer elimination until this child is actually visited; a
                # wide star must not spend its budget constructing siblings.
                stack.append((residual, tuple(updated), selected+(j,), score+weights[j], j))
        return finish(None, True)

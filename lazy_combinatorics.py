"""Optional, ordinary weak-apolarity cuts generated from Boolean proposals."""
from time import perf_counter

from sage.all import MixedIntegerLinearProgram, block_matrix


def dimension_program(data, rank, searched, checked=()):
    """The dimension equations, before adding necessary quiver inequalities."""
    lp = MixedIntegerLinearProgram(solver='SCIP')
    lp.set_binary(lp.default_variable())
    for degree in tuple(searched)+tuple(checked):
        keys = [p.lm() for basis in data.get_vss(degree).values() for p in basis]
        lp.add_constraint(lp.sum(1-lp[key] for key in keys) ==
                          data.ba.tm_target_out(rank, degree))
    return lp


class FlagCutOracle:
    """Bounded separation of globally valid incoming and outgoing flag cuts.

    Returning no cut only accepts a proposal for the current necessary
    relaxation. It does not certify compatible subspaces or an apolar ideal.
    """
    def __init__(self, data, searched, checked=(), *, node_limit=64, max_cuts=4,
                 statistics=None):
        from lazy_flag_cuts import FlagStar
        self.statistics = {} if statistics is None else statistics
        self.statistics.update(flag_calls=0, flag_cache_hits=0,
                               flag_seconds=0.0, flag_cuts=0)
        self.max_cuts = max_cuts
        self.node_limit = node_limit
        self.cache = {}
        stars = []
        Q = data.get_quiver_representation(tuple(searched), tuple(checked))
        for vertex in Q.vertices(sort=True):
            incoming = [(source, M) for source, _, M in Q.incoming_edges(vertex)]
            if incoming:
                blocks = [len(data.get_vss(tm)[weight]) for (tm, weight), _ in incoming]
                columns = [p.lm() for (tm, weight), _ in incoming
                           for p in data.get_vss(tm)[weight]]
                rows = [p.lm() for p in data.get_vss(vertex[0])[vertex[1]]]
                M = block_matrix([[M for _, M in incoming]])
                stars.append(FlagStar(M, blocks, columns, rows, node_limit=node_limit))
            outgoing = [(target, M) for _, target, M in Q.outgoing_edges(vertex)]
            if outgoing:
                blocks = [len(data.get_vss(tm)[weight]) for (tm, weight), _ in outgoing]
                columns = [p.lm() for (tm, weight), _ in outgoing
                           for p in reversed(data.get_vss(tm)[weight])]
                rows = [p.lm() for p in reversed(data.get_vss(vertex[0])[vertex[1]])]
                M = block_matrix([[M.T[::-1, ::-1] for _, M in outgoing]])
                stars.append(FlagStar(M, blocks, columns, rows, dual=True, node_limit=node_limit))
        self.stars = tuple(sorted(stars, key=lambda star: star.nrows*star.ncols))
        self.keys = tuple(dict.fromkeys(key for star in self.stars
                                       for key in star.column_keys+star.row_keys))
        self.statistics['flag_stars'] = len(stars)

    def __call__(self, values):
        start = perf_counter()
        self.statistics['flag_calls'] += 1
        try:
            signature = tuple(values[key] for key in self.keys)
            if signature in self.cache:
                self.statistics['flag_cache_hits'] += 1
                return self.cache[signature]
            cuts, seen = [], set()
            for star in self.stars:
                cut = star.find_cut(values)
                for name in ('nodes', 'rank_updates', 'budget_hits', 'coordinate_witness_skips'):
                    key = 'flag_'+name
                    self.statistics[key] = self.statistics.get(key, 0)+star.last_stats.get(name, 0)
                if cut is None or cut in seen:
                    continue
                seen.add(cut)
                cuts.append((dict(cut), 0))
                if len(cuts) >= self.max_cuts:
                    break
            if len(self.cache) >= 2048:
                self.cache.clear()
            self.cache[signature] = tuple(cuts)
            self.statistics['flag_cuts'] += len(cuts)
            return tuple(cuts)
        finally:
            self.statistics['flag_seconds'] += perf_counter()-start

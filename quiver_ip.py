from copy import copy


def get_flag_inequalities2(m,g,relation_size_bound=oo):
    """Yield source-column/target-row inequalities from compatible bases."""
    if m.nrows() == 0:
        # The zero target imposes no restriction; there is no identity-column
        # flag to append to the graph.
        yield ([],[])
        return
    m2 = block_matrix([[m,identity_matrix(m.base_ring(),m.nrows())]])
    g2 = copy(g)
    g2.add_vertex(m.ncols())
    for j in range(m.ncols(),m2.ncols()-1):
        g2.add_edge(j,j+1)

    lastnzs = [None for _ in range(m2.ncols())]
    for j in g2.topological_sort():
        col = m2.column(j)
        lastnz = 0 if col.is_zero() else next(len(col)-i for i,e in enumerate(col[::-1]) if e != 0)
        lastnzs[j] = max(lastnz,max((lastnzs[j2] for j2,_,_ in g2.incoming_edges(j)),default=0))
        
    def prunef(jxs,jxsout):
        nzs = [(lastnzs[j],j) for j in jxs]
        nzs.sort()
        complete = False
        for i,(nz,j) in enumerate(nzs):
            assert nz >= i+1
            if complete and j < m.ncols():
                return False
            if nz == i+1 and j < m.ncols():
                complete = True
        return True
        
    for jxs in get_fillings(m2,g2,[1]*m.ncols()+[0]*m.nrows(),relation_size_bound,prunef,lambda j: lastnzs[j]):
        rows = set(range(m.nrows()))
        cols = []
        for j in jxs:
            if j < m.ncols():
                cols.append(j)
            else:
                rows.remove(j - m.ncols())
        yield (list(rows),cols)

def get_fillings(m,g,costs=None,cost_bound=0,prunef=lambda cols,skip: True,sortkey = None):
    """Yield greedy column bases compatible with the graph and cost bound."""
    assert(len(g) == m.ncols())
    if costs is None:
        costs = [0]*m.ncols()
    g = g.transitive_reduction()
    below_cnts = [0 for _ in range(m.ncols())]
    for i,j,_ in g.edges(sort=False):
        below_cnts[j] += 1
    minelts = set([j for j,cnt in enumerate(below_cnts) if cnt == 0])
    def ideal_push(j):
        minelts.remove(j)
        for _,k,_ in g.outgoing_edges(j):
            below_cnts[k] -= 1
            if below_cnts[k] == 0:
                minelts.add(k)
    def ideal_pop(j):
        for _,k,_ in g.outgoing_edges(j):
            if below_cnts[k] == 0:
                minelts.remove(k)
            below_cnts[k] += 1
        minelts.add(j)
    while any(m[:,kx := k].is_zero() for k in minelts):
        ideal_push(kx)
    cols = []
    skip = set()
    def dfs(c):
        nonlocal m
        if len(minelts) == 0:
            yield list(cols)
        skiphere = []
        for j in sorted(minelts-skip,key=sortkey):
            try:
                cols.append(j)
                if c + costs[j] > cost_bound or not prunef(cols,skip):
                    cols.pop()
                    continue
                col = m.column(j)
                i = next(i for i,e in enumerate(col) if e != 0)
                row = m.row(i)
                col /= col[i]
                ideal_push(j)
                m -= col.column() * row.row()
                zeroed = []
                while any(m[:,kx := k].is_zero() for k in minelts):
                    ideal_push(kx)
                    zeroed.append(kx)
                for res in dfs(c+costs[j]):
                    yield res
                while zeroed:
                    ideal_pop(zeroed.pop())
                m += col.column() * row.row()
                ideal_pop(j)
                cols.pop()
            finally:
                skip.add(j)
                skiphere.append(j)
        for j in skiphere:
            skip.remove(j)
    return dfs(0)
    
                
                
def ip_to_z3(ip):
    """Translate a binary program, including rational constraints and bounds."""
    import z3
    solver = z3.Solver()
    by_index = {}
    for key in ip.default_variable().keys():
        variable = ip[key]
        if not ip.is_binary(variable):
            raise ValueError('ip_to_z3 requires binary variables')
        index = next(iter(variable.dict()))
        by_index[index] = z3.If(z3.Bool('p%d' % index), 1, 0)
        lo,hi = ip.get_min(variable),ip.get_max(variable)
        if lo is not None:
            solver.add(by_index[index] >= z3.RealVal(str(lo)))
        if hi is not None:
            solver.add(by_index[index] <= z3.RealVal(str(hi)))
    for lo,(indices,coefficients),hi in ip.constraints():
        expression = z3.Sum([z3.RealVal(str(c))*by_index[i] for i,c in zip(indices,coefficients)])
        if lo is not None:
            solver.add(expression >= z3.RealVal(str(lo)))
        if hi is not None:
            solver.add(expression <= z3.RealVal(str(hi)))
    return solver

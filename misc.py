
from copy import deepcopy, copy
from collections import Counter

# reimplementation of product from itertools which reorders its output to
# achieve maximum laziness 
def lproduct(*its):
    if not its:
        yield ()
        return
    its = [iter(it) for it in its]
    pools = [[] for e in its]
    for k in count():
        added = False
        for i,(pool,it) in enumerate(zip(pools,its)):
            try:
                pool.append(next(it))
                added = True
                for res in product(*pools[:i]+[pool[-1:]]+pools[i+1:]):
                    yield res
            except StopIteration:
                if len(pool) == 0:
                    return
        if not added:
            return
        
# creates a data structure representing families of submultisets of some
# universe set with two functions add_set and iter_sets. add_set adds a
# multiset to the collection and iter_sets returns an iterator over all
# multisets in the collection containing Slo and contained in Shi. Elements of
# sets must be hashable
class SetSystem:
    def __init__(self):
        self.sets = {}
        self.ei = -1
        from functools import cache
        self.key = cache(self.key)
    def key(self,s):
        self.ei += 1
        return self.ei
    def add_set(self,S,label=None):
        S = sorted(S, key=self.key)
        cur_sets = self.sets
        for s in S:
            cur_sets = cur_sets.setdefault(s,{})
        cur_sets[None] = label
    def remove_set(self,S):
        S = sorted(S, key=self.key)
        def rs(cur_sets,i):
            if i == len(S):
                del cur_sets[None]
            else:
                rs(cur_sets[S[i]], i+1)
                if len(cur_sets[S[i]]) == 0:
                    del cur_sets[S[i]]
        rs(self.sets,0)
    def iter_sets(self,Slo=[],Shi=None,Slolex=[]):
        from collections import Counter
        from copy import copy
        from heapq import heapify,heappush,heappop
        Slo = [self.key(s) for s in Slo]
        heapify(Slo)
        Slolex = [s for s in Slolex]
        heapify(Slolex)
        if Shi is not None:
            Shi = Counter(Shi)
        cur = []
        def dfs(cur_sets,Slolex):
            if None in cur_sets and len(Slo) == 0 and len(Slolex) == 0:
                yield (copy(cur),cur_sets[None])
            for e,sets1 in cur_sets.items():
                if e is None:
                    continue
                if (Shi is None or Shi.get(e,0) > 0) and \
                        (len(Slo) == 0 or self.key(e) <= Slo[0]) and \
                        (len(Slolex) == 0 or Slolex[0] <= e):
                    cur.append(e)
                    if Shi is not None:
                        Shi[e] -= 1
                    topushSlo = heappop(Slo) if len(Slo) > 0 and self.key(e) == Slo[0] else None
                    if len(Slolex) > 0 and e == Slolex[0]:
                        topushSlolex = heappop(Slolex)
                        for r in dfs(sets1,Slolex):
                            yield r
                        heappush(Slolex,topushSlolex)
                    else:
                        for r in dfs(sets1,[]):
                            yield r
                    if topushSlo is not None:
                        heappush(Slo,topushSlo)
                    if Shi is not None:
                        Shi[e] += 1
                    cur.pop()
        return dfs(self.sets,Slolex)
    def iter_unions(self,Shi,replacement=False):
        Shi = Counter(Shi)
        prev = []
        for s,k in self.iter_sets(Shi=Shi):
            prev.append(((s,),(k,)))
            yield (s,),(k,)
        for cnt in range(2,Shi.total()+1):
            nextprev = []
            for ss,ks in prev:
                for s in ss:
                    for e in s:
                        Shi[e] -= 1
                for s,k in self.iter_sets(Shi=Shi,Slolex=ss[-1]):
                    if replacement or s != ss[-1]:
                        nextprev.append( (ss+(s,),ks+(k,)) )
                        yield (ss+(s,),ks+(k,))
                for s in ss:
                    for e in s:
                        Shi[e] += 1
            prev = nextprev
            
class BinaryProgram:
    def __init__(self,lp):
        self.lp = copy(lp)
        import pyscipopt
        self.lp.get_backend()._get_model().freeTransform()
        self.lp.get_backend()._get_model().setEmphasis(pyscipopt.SCIP_PARAMEMPHASIS.FEASIBILITY)
        # self.lp.get_backend()._get_model().setPresolve(pyscipopt.SCIP_PARAMSETTING.OFF)
        # self.lp.get_backend()._get_model().setPresolve(pyscipopt.SCIP_PARAMSETTING.FAST)
        self.psol = set()
        self.has_solution = False
    def set_min(self, x, v):
        assert x in self.lp.default_variable().keys()
        v = int(v)
        self.make_modifiable()
        self.lp.set_min(self.lp[x], v)
        if v == 1:
            assert (x,1) not in self.psol
            assert (x,0) not in self.psol
            self.psol.add((x,1))
        else:
            self.psol.remove((x,1))
    def set_max(self, x, v):
        assert x in self.lp.default_variable().keys()
        v = int(v)
        self.make_modifiable()
        self.lp.set_max(self.lp[x], v)
        if v == 0:
            assert (x,0) not in self.psol
            assert (x,1) not in self.psol
            self.psol.add((x,0))
        else:
            self.psol.remove((x,0))
    def get_min(self, x):
        assert x in self.lp.default_variable().keys()
        return int(self.lp.get_min(self.lp[x]))
    def get_max(self, x):
        assert x in self.lp.default_variable().keys()
        return int(self.lp.get_max(self.lp[x]))
    def extend(self):
        if self.feasible():
            sol = self.lp.get_values(self.lp.default_variable())
            sol = [(x,int(round(v))) for x,v in sol.items()]
            return sol
    def feasible(self):
        from sage.numerical.mip import MIPSolverException
        try:
            # self.lp.get_backend()._get_model().hideOutput(False)
            self.has_solution = True
            self.lp.solve()
            return True
        except MIPSolverException:
            # A solver failure or resource limit is not an infeasibility proof.
            if str(self.lp.get_backend()._get_model().getStatus()) != 'infeasible':
                raise
            # self.lp.get_backend()._get_model().freeTransform()
            # self.lp.add_constraint( self.lp.sum(self.lp[x] if v==1 else 1-self.lp[x] for x,v in self.psol) 
            #                        <= len(self.psol) - 1 )
            return False
    def make_modifiable(self):
        if self.has_solution:
            self.lp.get_backend()._get_model().freeTransform()
            self.has_solution = False
        
class BinaryProgramSCIPReopt:
    def __init__(self,lp):
        self.M = copy(lp).get_backend()._get_model()
        vs = self.M.getVars()
        self.vars = { x : vs[next(iter(lp[x].dict().keys()))] for x in lp.default_variable().keys() }
        self.M.enableReoptimization()
        self.psol = set()
    def set_min(self, x, v):
        assert x in self.vars
        if v == 1:
            assert (x,1) not in self.psol
            assert (x,0) not in self.psol
            self.psol.add((x,1))
        elif v == 0:
            self.psol.remove((x,1))
        else:
            raise ValueError("set_min: v needs to be 0 or 1")
    def set_max(self, x, v):
        assert x in self.vars
        if v == 0:
            assert (x,0) not in self.psol
            assert (x,1) not in self.psol
            self.psol.add((x,0))
        elif v == 1:
            self.psol.remove((x,0))
        else:
            raise ValueError("set_max: v needs to be 0 or 1")
    def get_min(self, x):
        assert x in self.vars
        return 1 if (x,1) in self.psol else 0
    def get_max(self, x):
        assert x in self.vars
        return 0 if (x,0) in self.psol else 1
    def extend(self):
        from pyscipopt import quicksum
        self.M.freeReoptSolve()
        self.M.chgReoptObjective(quicksum( self.vars[x] if v == 1 else -self.vars[x] for x,v in self.psol),"maximize")
        target = len([_ for _,v in self.psol if v==1])
        # self.M.hideOutput(False)
        self.M.optimize()
        if self.M.getStatus() != 'optimal' or int(self.M.getObjVal()) < target:
            return
        else:
            sol = self.M.getBestSol()
            sol = [ (x, int(sol[v])) for x, v in self.vars.items() ]
            return sol
    def feasible(self):
        from pyscipopt import quicksum
        self.M.freeReoptSolve()
        self.M.chgReoptObjective(quicksum( self.vars[x] if v == 1 else -self.vars[x] for x,v in self.psol),"maximize")
        target = len([_ for _,v in self.psol if v==1])
        # self.M.hideOutput(False)
        self.M.optimize()
        return not (self.M.getStatus() != 'optimal' or int(self.M.getObjVal()) < target)
    
def bp_integer_points(bp,xs=None):
    xs = xs or list(bp.lp.default_variable().keys())
    st = []
    def dfs(psol):
        if not bp.feasible():
            return
        if len(psol) == len(xs):
            yield copy(psol)
            return
        x = xs[len(psol)]
        print('%s %s' % (''.join(st),str(x)))
        st.append(' ')
        bp.set_min(x,1)
        psol[x] = 1
        for sol in dfs(psol):
            yield sol
        bp.set_min(x,0)
        st[-1] = '.'
        bp.set_max(x,0)
        psol[x] = 0
        for sol in dfs(psol):
            yield sol
        bp.set_max(x,1)
        del psol[x]
        st.pop()
    return dfs({})
        
# function to enumerate integer points of a polytope defined by input linear program
# (sage MixedIntegerLinearProgram). If xs, a subset of variables, is provided,
# this problem is solved for the projection of the polytope away from the
# variables not in xs (solutions with integer values for the xs and possibly
# noninteger values for the rest, achieving all the possible xs values).
def lp_integer_points(lp,xs=None,fullsol=True,prunef=lambda psol: True):
    from copy import deepcopy
    from sage.numerical.mip import MIPSolverException
    lp = deepcopy(lp)
    if xs is None:
        xs = list(lp.default_variable().keys())
    sol = {x : lp.get_min(lp[x]) for x in xs 
           if lp.get_min(lp[x]) == lp.get_max(lp[x])}
    st = []
    def dfs(check_solvable=True):
        try:
            if check_solvable:
                lp.solve()
        except MIPSolverException:
            backend = lp.get_backend()
            if not hasattr(backend, '_get_model') or str(backend._get_model().getStatus()) != 'infeasible':
                raise
            return
        csol = lp.get_values(lp.default_variable())
        remxs = [x for x in xs if lp.get_min(lp[x]) < lp.get_max(lp[x])]
        if len(remxs) == 0:
            if fullsol:
                yield csol
            else:
                yield copy(sol)
            return
        x = max(remxs, key=lambda x: abs(csol[x]-round(csol[x])))
        v = math.floor(csol[x]+1e-10)
        omin = lp.get_min(lp[x])
        omax = lp.get_max(lp[x])
        if v == omax:
            v -= 1
        assert v >= lp.get_min(lp[x])
        assert v+1 <= lp.get_max(lp[x])
        print('%s%s %d %.2f %d' % (''.join(st),str(x),lp.get_min(lp[x]),
                                 csol[x],lp.get_max(lp[x])))
        hi_first = csol[x] - v >= 0.5
        if hi_first:
            lp.set_min(lp[x],v+1)
            st.append(' ')
            if v+1 == lp.get_max(lp[x]):
                sol[x] = v+1
                if prunef(sol):
                    for res in dfs(abs(csol[x]-(v+1)) > 1e-10):
                        yield res
                del sol[x]
            else:
                for res in dfs(abs(csol[x]-(v+1)) > 1e-10):
                    yield res
            lp.set_min(lp[x],omin)
            st[-1] = '.'
        else:
            st.append(' ')
        lp.set_max(lp[x],v)
        if v == lp.get_min(lp[x]):
            sol[x] = v
            if prunef(sol):
                for res in dfs(abs(csol[x]-v) > 1e-10):
                    yield res
            del sol[x]
        else:
            for res in dfs(abs(csol[x]-v) > 1e-10):
                yield res
        lp.set_max(lp[x],omax)
        if not hi_first:
            st[-1] = '.'
            lp.set_min(lp[x],v+1)
            if v+1 == lp.get_max(lp[x]):
                sol[x] = v+1
                if prunef(sol):
                    for res in dfs(abs(csol[x]-(v+1)) > 1e-10):
                        yield res
                del sol[x]
            else:
                for res in dfs(abs(csol[x]-(v+1)) > 1e-10):
                    yield res
            lp.set_min(lp[x],omin)
        st.pop()
    return dfs()

def get_positive_constraints(points,xs):
    xsix = {x:i for i,x in enumerate(xs)}
    n = len(xsix)
    R = PolynomialRing(QQ,'x',n)
    return frobby.alexander_dual(R.ideal([prod(R.gen(xsix[m]) for m in pt if m in xsix) for pt in points]))
    # return R.ideal(1).intersection(*[R.ideal([R.gen(xsix[m]) for m in pt if m in xsix]) for pt in points])

def add_positive_constraints(lp,xs,constraints):
    assert len(xs) == constraints.ring().ngens()
    for not_all_missing in constraints.gens():
        if not not_all_missing.is_zero():
            lp.add_constraint(lp.sum(lp[xs[i]] for i,_ in not_all_missing.exponents()[0].sparse_iter()) <= not_all_missing.degree()-1)

def get_ideal_from_points(ba, pts):
    A = block_matrix([ [matrix(1, ba.nvars, lambda i,j: 1)], [ba.vwts],
                      [-identity_matrix(ba.nvars)[::-1]] ])
    A = A[A.pivot_rows(),:]
    R = PolynomialRing(ba.F, ba.R0.gens()[:ba.nvars], order=TermOrder(A))
    cur = 0
    xss = []
    for d in ba.dims:
        xss.append(R.gens()[cur:cur+d])
        cur += d
    I = R.ideal(1)
    for pt in pts:
        eqs = []
        for fac, xs in zip(pt,xss):
            e0, x0 = next((e,x) for e,x in zip(fac,xs) if e!=0)
            eqs.extend([e0*x - e*x0 for e,x in zip(fac, xs) if x != x0])
        I = I.intersection(R.ideal(eqs))
    return I
            
def ideal_to_borel_fixed(ba,I):
    xs = []
    for x in ba.Bxs:
        exponential = identity_matrix(ba.F,ba.nvars)
        power = identity_matrix(ba.F,ba.nvars)
        for k in range(1,ba.nvars+1):
            power *= x
            if power.is_zero():
                break
            exponential += power/factorial(k)
        else:
            raise ValueError('a raising matrix must be nilpotent')
        xs.append([I.ring().sum(c*I.ring().gen(i) for i,c in enumerate(exponential.column(j)))
                   for j in range(ba.nvars)])
    
    def torus_degen(I):
        out = []
        for p in I.groebner_basis():
            wt = ba.polynomial_weight(p.lm())
            out.append(sum(m*p.monomial_coefficient(m) for m in p.monomials() if 
                       ba.polynomial_weight(m) == wt))
        return I.ring().ideal(out)
        
    while True:
        print(I)
        J = torus_degen(I)
        for x in xs:
            J = I.ring().ideal([p(x) for p in J.gens()])
            J = torus_degen(J)
        if J == I:
            return J
        I = J

            
    
    

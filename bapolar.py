
from itertools import *
from operator import add,sub
from functools import cache
from multigraded_gb import multigraded_groebner_basis


def full_search(ba,r,deg_bound=2,tperp_codim_bound=0,J=None,mode=('individual',100),test_squares=False,backend=None):
    tm_groups = {}
    for k in range(1,deg_bound+1):
        for tm in IntegerVectors(k,len(ba.dims)):
            tm = tuple(tm)
            if ba.tm_codim_tperp(tm) < tperp_codim_bound:
                continue
            tm_groups.setdefault((sum(tm),ba.tm_codim_tperp(tm)),[]).append(tm)
    tmss = [tms for _,tms in sorted(tm_groups.items())]
    print(tmss)
    return search_by_sequence(ba,r,tmss,J,mode=mode,test_squares=test_squares,backend=backend)

def full_search_by_deg(ba,r,deg_bound=2,J=None,mode=('individual',100),test_squares=False,backend=None):
    tmss = [list(map(tuple,IntegerVectors(k,len(ba.dims)))) for k in range(1,deg_bound+1)]
    return search_by_sequence(ba,r,tmss,J,mode=mode,test_squares=test_squares,backend=backend)

def search_by_sequence(ba,r,tmss,J=None,mode=('individual',100),test_squares=False,backend=None):
    backend = ba._resolve_backend(backend)
    together = mode == 'together'
    individual = type(mode) is tuple and mode[0] == 'individual'
    def has_target_series(lower,upper):
        return lower.hilbert_series() == ba.target_hilbert_series_td(r) and \
               upper.hilbert_series() == ba.target_hilbert_series_td(r) and \
               ba.multigraded_hilbert_series(lower) == ba.target_hilbert_series(r) and \
               ba.multigraded_hilbert_series(upper) == ba.target_hilbert_series(r)
    def dfs(J,tmsi):
        try:
            tms = tmss[tmsi]
        except IndexError:
            yield J
            return
        d = sum(tms[0])
        bounds, ltIlb, ltIub = ba.codimension_bounds(J,d)
        if has_target_series(ltIlb,ltIub):
            # A bounded basis can have the target series while an omitted
            # higher-degree S-polynomial supplies another leading monomial.
            # Only a genuine full basis can certify completion in all degrees.
            preliminary_lower = ltIlb
            flat,back = IdealFamily(ba,J).forget_xs()
            basis = flat.groebner_basis(algorithm='libsingular:std')
            J = J.ring().ideal([p(back) for p in basis])
            if any(p.is_one() for p in J.gens()):
                return
            ltIlb = ba.contained_leading_term_ideal(J)
            ltIub = ba.containing_leading_term_ideal(J)
            # The preliminary lower ideal already has the target function.
            # Any further universally present monomial makes that function
            # too small, including at degrees absent from the search schedule.
            if any(m not in preliminary_lower for m in ltIlb.gens()):
                return
            if has_target_series(ltIlb,ltIub):
                yield J
                return
            bounds = {tuple(tm): [0,0] for tm in IntegerVectors(d,len(ba.dims))}
            for m in ltIub.normal_basis(d):
                bounds[ba.polynomial_tm(m)][0] += 1
            for m in ltIlb.normal_basis(d):
                bounds[ba.polynomial_tm(m)][1] += 1
        core = ba.ideal_constant_generators(J)
        mod = ba.zero if core.is_zero() else JDat(ba,core)
        tms = tuple(sorted([tm for tm in tms if
            not all(bound == min(ba.tm_dim(tm),r) for bound in bounds.get(tm, (0, 0))) ]))
        if len(tms) == 0:
            for res in dfs(J, tmsi+1):
                yield res
            return
        maxdincrease = max(0,min(max(d-1, ba.T.degree()-d),r-d))
        tmcs = tuple(sorted(set([tuple(map(add,tm,tma)) for tm in tms for k in range(1,maxdincrease+1)
                             for tma in IntegerVectors(k,len(ba.dims)) ])))
        def get_square_tests(tms):
            if not test_squares:
                return []
            existing_tms = list(set(list(tms)+[ba.polynomial_tm(p) for p in mod.J.gens() if not p.is_zero()]))
            mindegree = min(sum(tm) for tm in existing_tms)
            return tuple(set([ tuple(map(add,tm1,tm2)) for tm1,tm2 in combinations_with_replacement(existing_tms,2)
                                     if sum(tm1) + sum(tm2) <= d + mindegree ]))
        square_tests = get_square_tests(tms)
        if together:
            for extension in ba.get_ideals_for_tm(r, tms, tmcs, J, mod=mod, square_tests=square_tests,backend=backend):
                for res in dfs(extension,tmsi+1):
                    yield res
        elif individual:
            ibatch = mode[1]
            tmcss = [tuple([tmc for tmc in tmcs if all(e <= f for e,f in zip(tm,tmc))])
                          for tm in tms]
            square_testss = [get_square_tests([tm]) for tm in tms]
            if J.is_zero():
                tmcss = [tuple([tmc for tmc in tmcscur if all(e > 0 or f == 0 for e,f in zip(tm,tmc)) ])
                         for tmcscur,tm in zip(tmcss,tms)]
            tmcs_last_check = tuple([tmc for tmc in tmcs
                          if len([tm for tm in tms if all(e <= f for e,f in zip(tm,tmc))]) > 1 ])
            square_tests_last_check = tuple([tm for tm in square_tests if
                                       [tm in square_tests_cur for square_tests_cur in square_testss ].count(True) != 1 ])
            gens = [ba.get_ideals_for_tm(r,(tm,),tmcscur,J,mod=mod,simplify_existing=False,square_tests=square_tests_cur,backend=backend)
                    for tm,tmcscur,square_tests_cur in zip(tms,tmcss,square_testss)]
            def constrs(tm,sols):
                from sage.libs.singular.groebner_strategy import GroebnerStrategy
                xs = [x.lm() for x in mod.get_vs(tm)]
                pts = [ tuple(sorted([ x for x in xs if Jn.normal_form( liftR(x,J.ring()) ) == liftR(x,J.ring()) ]))
                        for J in sols for Jn in [GroebnerStrategy(J)] ]
                return (pts,get_positive_constraints(pts,xs))

            batched_gen = lambda tm,gen: ((sols,)+ constrs(tm,sols) for sols in batched(gen,ibatch))
            gens = [batched_gen(tm,gen) for tm,gen in zip(tms,gens)]

            for solss in lproduct(*map(enumerate,gens)):
                print ('index choice %d' % tmsi,[i for i,_ in solss])
                join_degrees = tms+tmcs_last_check
                oracle = None
                if backend == 'scip_lazy':
                    from lazy_combinatorics import dimension_program, FlagCutOracle
                    lp = dimension_program(mod,r,(),join_degrees)
                    mod.add_square_constraints(lp,(),join_degrees,square_tests_last_check)
                    mod.add_square_bounds(lp,r,square_tests_last_check)
                    oracle = FlagCutOracle(mod,(),join_degrees)
                else:
                    lp = mod.get_linear_program(r,(),join_degrees,square_tests=square_tests_last_check)
                pttosol = {}
                for tm,(_,(sols,pts,curconstrs)) in zip(tms,solss):
                    xs = [x.lm() for x in mod.get_vs(tm) ]
                    add_positive_constraints(lp,xs,curconstrs)
                    for sol,pt in zip(sols,pts):
                        pttosol.setdefault((tm,pt),[]).append(sol)
                bp = ba._make_binary_program(lp,backend,oracle=oracle)
                for sol in bp_integer_points(bp,[x.lm() for tm in tms for x in mod.get_vs(tm)]):
                    # An empty complement still selects a candidate component.
                    tmpt = {tm: [] for tm in tms}
                    for x,v in sol.items():
                        if v == 0:
                            tm = ba.polynomial_tm(x)
                            if tm in tms:
                                tmpt.setdefault(tm,[]).append(x)
                    for solscur in product(*[pttosol[(tm,tuple(sorted(tmpt[tm])))] for tm in tms]):
                        joined = ba.sum_ideals(solscur,common_params=ba.num_params(J))
                        for extension in ba.get_ideals_for_tm(r, (), tms+tmcs_last_check, joined,
                                                          mod=mod, square_tests=square_tests_last_check,backend=backend):
                            for res in dfs(extension,tmsi+1):
                                yield res
        else:
            raise ValueError('mode invalid')
    return dfs(ba.R0.ideal() if J is None else J,0)


class BorderApolarity:
    def __init__(self, Tinfo, basis=True, nonparam_weight=10, backend='scip_eager'):
        self.backend = backend
        self._resolve_backend()
        self.T, self.dims, self.vwts, self.xs = Tinfo
        self.xs = list(self.xs)
        # Validate the supplied primal action before taking its dual.
        weights = self.vwts.change_ring(QQ)
        for exponent in self.T.exponents():
            weight = weights * vector(ZZ, exponent)
            if not weight.is_zero():
                raise ValueError('the supplied torus must fix the tensor: '
                                 'exponent %s has weight %s' % (exponent, weight))
        for i, x in enumerate(self.xs):
            if self.raise_polynomial(self.T, x):
                raise ValueError('supplied primal raising operator %d '
                                 'does not annihilate the tensor' % i)
        self.nonparam_weight = nonparam_weight
        self.xs = [-x.T for x in self.xs]
        self.vwts = -self.vwts
        if basis:
            self.Bxs = self.xs
        else:
            self.Bxs = basis_of_lie_algebra(self.xs)
        self.F = self.T.base_ring()
        self.nvars = sum(self.dims)
        # Compatibility name: parameters now immediately follow tensor variables.
        self.nvarsx = self.nvars
        self.vixs = [0]
        for s in self.dims:
            self.vixs.append(self.vixs[-1] + s)
        self.Tdeg = [0 for i in range(len(self.dims))]
        e = self.T.exponents()[0]
        for i,k in e.sparse_iter():
            self.Tdeg[ next(j for j in range(len(self.dims))
                            if i < sum(self.dims[:j+1])) ] += k
        self.Tdeg = tuple(self.Tdeg)

        self.get_ring = cache(self.get_ring)
        self.R0 = self.get_ring()
        self.zero = JDat(self,self.R0.ideal())
        self.tm_dim = cache(self.tm_dim)
        self.tm_dim_tperp = cache(self.tm_dim_tperp)
        self.tm_codim_tperp = cache(self.tm_codim_tperp)
        self.tm_target_out = cache(self.tm_target_out)
        self.target_hilbert_series = cache(self.target_hilbert_series)
        self.target_hilbert_series_td = cache(self.target_hilbert_series_td)
        self.Tperp = cache(self.Tperp)
        self.leading_monomial_multiples = cache(self.leading_monomial_multiples)

    def _resolve_backend(self, backend=None):
        backend = self.backend if backend is None else backend
        if backend not in ('z3','scip_eager','scip_lazy'):
            raise ValueError("backend must be 'z3', 'scip_eager', or 'scip_lazy'")
        return backend

    def _make_binary_program(self, lp, backend=None, *, oracle=None, use_callback=True):
        backend = self._resolve_backend(backend)
        if backend == 'z3':
            from z3_backend import Z3BinaryProgram
            return Z3BinaryProgram(lp)
        if backend == 'scip_lazy':
            if oracle is None:
                raise ValueError('scip_lazy requires a flag-cut oracle')
            from scip_lazy import LazyBinaryProgram
            return LazyBinaryProgram(lp,oracle,statistics=oracle.statistics,
                                     use_callback=use_callback)
        return BinaryProgram(lp)


    def get_ring(self, params=0):
        if int(params) != params or params < 0:
            raise ValueError('params must be a nonnegative integer')
        params = int(params)
        lets = 'abcdefghijklmnopqrsuvwyz'
        names = ['%s%d' % (lets[i],j) for i,d in enumerate(self.dims) for j in range(d)]
        names += ['t%d' % j for j in range(params)]
        order = TermOrder('wdegrevlex',[self.nonparam_weight]*self.nvars)
        if params:
            order += TermOrder('degrevlex',params)
        return PolynomialRing(self.F,names,order=order)

    def num_params(self, J):
        """Parameter coordinates follow the fixed block of tensor variables."""
        count = J.ring().ngens()-self.nvars
        if count < 0:
            raise ValueError('ideal ring has fewer variables than the tensor')
        return count

    def get_ring_order(self):
        # Total degree first ensures a well-order even for negative weights.
        order = block_matrix([[matrix(1,self.nvars,lambda i,j: 1)],
                              [self.vwts],[-identity_matrix(self.nvars)[::-1]]])
        order = order[order.pivot_rows(),:]
        return PolynomialRing(self.F,self.R0.variable_names(),order=TermOrder(order))

    def raise_polynomial(self,p,x):
        """Apply a dual raising matrix as a derivation; parameters are fixed."""
        R = p.parent()
        by_column = {}
        for (i,j),coefficient in x.dict().items():
            by_column.setdefault(j,[]).append((i,coefficient))
        return R.sum(p.derivative(R.gen(j))*R.sum(c*R.gen(i) for i,c in entries)
                     for j,entries in by_column.items())

    def borel_closure(self,J):
        """Close an ideal under the supplied raising derivations."""
        return J.ring().ideal([q for p in J.gens() for q in self.lie_orbit(p)])

    def x_weight(self, x):
        i,j = x.nonzero_positions()[0]
        wt = tuple(self.vwts.column(i)-self.vwts.column(j))
        for i,j in x.nonzero_positions()[1:]:
            assert wt == tuple(self.vwts.column(i)-self.vwts.column(j))
        return wt

    def lm(self, p, toR0 = False):
        R = self.R0 if toR0 else p.parent()
        if p.is_zero():
            return R.zero()
        return R.prod(R.gen(x)**k for x,k in
                p.lm().exponents()[0][:self.nvars].sparse_iter())


    def leading_term_coefficients(self,J):
        tss = SetSystem()
        for p in J.gens():
            m = self.lm(p)
            if not m.is_constant():
                tss.add_set(emultiset(m),p.coefficient(m))
        return tss

    def get_param_ideal(self,J):
        if self.num_params(J) == 0:
            return None,None
        R = PolynomialRing(self.F,J.ring().gens()[self.nvarsx:],implementation='singular')
        substitution = J.ring().hom((R.zero(),)*self.nvarsx+R.gens(),R)
        def coerce(t):
            return substitution(t)
        I = R.ideal([coerce(p) for p in J.gens() if self.lm(p).is_constant()])
        return I,coerce

    def family_dimension(self,J):
        I,_ = self.get_param_ideal(J)
        if I is None:
            return 0
        return I.dimension()

    def lift_param(self,R,t):
        tg = t.parent().ngens()
        Rg = R.ngens()-self.nvarsx
        assert Rg >= tg or all(next(tt.exponents()[0].sparse_iter())[0] < Rg for tt in t.variables())
        return t.parent().hom(R.gens()[self.nvarsx:self.nvarsx+tg]+(R.zero(),)*(tg-Rg),R)(t)

    def get_ideals_for_tm(self, r, tms=[], tmcs=[], J = None, lp_interval_length_bound=oo,
                          preset_choices = {}, mod=None, simplify_existing=True, modify_lp = lambda lp: None,
                          square_tests=[], cut_statistics=None,
                          cut_node_limit=64, subspace_budget=0, backend=None):
        """Enumerate ideal families using z3, scip_eager, or scip_lazy."""
        backend = self._resolve_backend(backend)
        return self._get_ideals_for_tm(
            r,tms,tmcs,J,lp_interval_length_bound=lp_interval_length_bound,
            preset_choices=preset_choices,mod=mod,simplify_existing=simplify_existing,
            modify_lp=modify_lp,square_tests=square_tests,cut_statistics=cut_statistics,
            cut_node_limit=cut_node_limit,subspace_budget=subspace_budget,backend=backend,
            cut_strategy='lazy' if backend == 'scip_lazy' else 'eager')

    def _get_ideals_for_tm(self, r, tms=[], tmcs=[], J = None, lp_interval_length_bound=oo,
                          preset_choices = {}, mod=None, simplify_existing=True, modify_lp = lambda lp: None,
                          square_tests=[], cut_strategy='eager', cut_statistics=None,
                          cut_node_limit=64, subspace_budget=0, backend=None):
        # Hybrid and outer-loop separation are retained for audit experiments.
        backend = self._resolve_backend(backend)
        if cut_strategy not in ('eager','lazy','hybrid','resolve'):
            raise ValueError("cut_strategy must be eager, lazy, hybrid, or resolve")
        if (backend == 'scip_lazy') != (cut_strategy != 'eager'):
            raise ValueError('non-eager separation requires the scip_lazy backend')
        if mod is None:
            mod = self.zero
        if mod.ba is not self:
            raise ValueError('mod must belong to this BorderApolarity instance')
        has_core = not mod.J.is_zero()
        starts_from_core = J is None
        if J is None:
            J = self.R0.ideal([liftR(p,self.R0) for p in mod.J.gens()])
        elif has_core:
            # Quotient coordinates are valid only for extensions containing K.
            J += J.ring().ideal([liftR(p,J.ring()) for p in mod.J.gens()])
        tms = tuple(tms)
        tmcs = tuple(tmcs)
        square_tests = tuple(square_tests)
        tmsall = tms+tmcs
        # Counting pivots does not need the expensive Borel-compatible order.
        monomials_by_tm = {tm: tuple(v.lm() for vs in mod.get_vss(tm).values() for v in vs)
                           for tm in tmsall}

        def gb(J):
            # Only S-pairs in the downset of the degrees under consideration
            # can affect these tests. Parameters still have unbounded degree.
            degrees = tmsall or ((0,)*len(self.dims),)
            return J.ring().ideal(multigraded_groebner_basis(J,self.dims,degrees))

        # JDat already certified the default core's Borel invariance.
        # Re-closing its generators can produce thousands of redundant
        # products, especially when no ordinary degree is being searched.
        initial = J if starts_from_core else self.borel_closure(J)
        J = gb(initial)
        core_start_generators = tuple(J.gens()) if starts_from_core else None
        original_params = self.num_params(J)


        def vktolm(vk):
            return mod.get_vss(vk[0])[vk[1]][vk[2]].lm()

        if cut_strategy in ('eager','hybrid'):
            lp = mod.get_linear_program(r,tms,tmcs,
                 relation_size_bound=(lp_interval_length_bound if cut_strategy == 'eager' else 1),
                 square_tests=square_tests)
        else:
            from lazy_combinatorics import dimension_program
            lp = dimension_program(mod,r,tms,tmcs)
            mod.add_square_constraints(lp,tms,tmcs,square_tests,
                                      relation_size_bound=lp_interval_length_bound)
            mod.add_square_bounds(lp,r,square_tests)
        if subspace_budget:
            from subspace_cuts import add_subspace_constraints
            subspace_result = add_subspace_constraints(lp,mod,tms,tmcs,subspace_budget)
            if cut_statistics is not None:
                cut_statistics['subspaces'] = subspace_result.statistics
        modify_lp(lp)
        if cut_strategy == 'eager':
            bp = self._make_binary_program(lp,backend)
        else:
            from lazy_combinatorics import FlagCutOracle
            oracle = FlagCutOracle(mod,tms,tmcs,node_limit=cut_node_limit,
                                   statistics=cut_statistics)
            bp = self._make_binary_program(lp,backend,oracle=oracle,
                                           use_callback=cut_strategy != 'resolve')

        def is_unset(vk):
            m = vktolm(vk)
            return bp.get_min(m) == 0 and bp.get_max(m) == 1

        tss = self.leading_term_coefficients(J)
        for tm in tms+tmcs:
            for m in monomials_by_tm[tm]:
                if any(t.is_constant() for _,t in tss.iter_sets(Shi=emultiset(m))):
                    bp.set_min(m,1)

        def fixed_point(J,gb_needed=True,do_square_tests=False):
            bp_restore = []
            try:
                newrel = True
                while newrel:
                    newrel = False
                    if not bp.feasible():
                        return
                    if gb_needed:
                        J = gb(J)
                        gb_needed = False
                    # A bounded basis can retain high-degree generators beside 1.
                    if any(p.is_one() for p in J.gens()):
                        return
                    leading_coefficient_by_monomial = {}
                    for m,t in self.leading_terms_in_degrees(J,tmsall):
                        if has_core and liftR(m,mod.R) in mod.ltJ:
                            continue
                        if bp.get_min(m) == 0:
                            if bp.get_max(m) == 0:
                                J += t
                                newrel = True
                                gb_needed = True
                            elif t.is_constant():
                                bp.set_min(m,1)
                                bp_restore.append((m,1))
                                newrel = True
                            else:
                                leading_coefficient_by_monomial.setdefault(t,set()).add(m)
                    for t, ms in leading_coefficient_by_monomial.items():
                        ms = [m for m in ms if bp.get_min(m) == 0]
                        if not bp.probe_ones(ms):
                            J += t
                            newrel = True
                            gb_needed = True
                    if do_square_tests and len(square_tests) > 0:
                        print("SQUARE TESTS")
                        if gb_needed:
                            J = gb(J)
                            gb_needed = False
                        if (core_start_generators is not None and J.ring() is self.R0 and
                                tuple(J.gens()) == core_start_generators):
                            II = mod.get_core_square(square_tests)
                        else:
                            II = square(self,J,square_tests)
                        leading_coefficient_by_monomial = {}
                        for m,t in self.leading_terms_in_degrees(II,square_tests):
                            if m.is_one():
                                continue
                            if bp.get_min((m,2)) == 0:
                                if bp.get_max((m,2)) == 0:
                                    J += t
                                    newrel = True
                                    gb_needed = True
                                elif t.is_constant():
                                    bp.set_min((m,2),1)
                                    bp_restore.append(((m,2),1))
                                    newrel = True
                                else:
                                    leading_coefficient_by_monomial.setdefault(t,set()).add(m)
                        for t, ms in leading_coefficient_by_monomial.items():
                            ms = [m for m in ms if bp.get_min((m,2)) == 0]
                            if not bp.probe_ones((m,2) for m in ms):
                                J += t
                                newrel = True
                                gb_needed = True

                J,_ = self.quick_simplify((J,[J.ring().one()]),0 if simplify_existing else original_params)
                yield J
            finally:
                for m,hi in bp_restore:
                    if hi == 1:
                        bp.set_min(m,0)
                    else:
                        bp.set_max(m,1)


        from copy import deepcopy
        vkstart,vkbelowcnt,wkabove = mod.get_poset_info_for_search((), (), tms)
        vkstart = deepcopy(vkstart)
        vkbelowcnt = deepcopy(vkbelowcnt)
        processed = [0]
        vstr_width = [0]
        chosen_vks = []
        pr_st = []
        def dfs(J):
            def vkremove(vk,added=None):
                vkstart.remove(vk)
                for wk in wkabove[vk]:
                    vkbelowcnt[wk] -= 1
                    if vkbelowcnt[wk] == 0:
                        vkstart.add(wk)
                        if added is not None:
                            added.append(wk)
                processed[0] += 1
                return added
            def vkadd(vk,removed=None):
                for wk in wkabove[vk]:
                    if vkbelowcnt[wk] == 0:
                        vkstart.remove(wk)
                        if removed is not None:
                            removed.append(wk)
                    vkbelowcnt[wk] += 1
                vkstart.add(vk)
                processed[0] -= 1
                return removed

            num_in = {tm: sum(bp.get_min(m) == 1 for m in monomials_by_tm[tm]) for tm in tmsall}
            num_out = {tm: sum(bp.get_max(m) == 0 for m in monomials_by_tm[tm]) for tm in tmsall}

            set_stack = []
            set_to_process = [vk for vk in vkstart if not is_unset(vk)]
            while len(set_to_process) > 0:
                vk = set_to_process.pop()
                set_stack.append(vk)
                added = vkremove(vk,[])
                for wk in added:
                    if not is_unset(wk):
                        set_to_process.append(wk)

            def heuristic(vk):
                tm, wt, vi = vk
                tmlast, wtlast, vilast = chosen_vks[-1] if len(chosen_vks) > 0 else (None, None, None)
                return (sum(tm), max(tm), self.tm_dim_tperp(tm)-num_in[tm]-num_out[tm],
                        0 if tm == tmlast and wt == wtlast else 1, sum(wt))

            try:
                vk = min(vkstart,key=heuristic)
            except ValueError:
                while len(set_stack) > 0:
                    vk = set_stack.pop()
                    vkadd(vk)
                yield J
                return

            set_stack.append(vk)
            vkremove(vk)
            chosen_vks.append(vk)
            try:
                tm,wt,vi = vk
                vs = mod.get_vss(tm)[wt]
                v = vs[vi]

                if len(chosen_vks) == 1 or chosen_vks[-2][0] != tm:
                    sqtest = list(fixed_point(J,gb_needed=False,do_square_tests=True))
                    if len(sqtest) == 0:
                        return
                    J = sqtest[0]

                assert is_unset(vk)

                def printstep(extra=''):
                    remhi = len(monomials_by_tm[tm]) - self.tm_target_out(r,tm) - num_in[tm]
                    remlo = self.tm_target_out(r,tm) - num_out[tm]
                    vstr = str(v.lm())
                    vstr_width[0] = max(vstr_width[0],len(vstr))
                    print ('%s %s params=%d %s%d %d %s' % (str(tm),vstr.rjust(vstr_width[0]),
                                                self.num_params(J),''.join(pr_st),remhi,remlo,extra))
                printstep()

                def plus_cur(J):
                    count = self.num_params(J)
                    tail = [w for w in vs[:vi] if bp.get_min(w.lm()) == 0]
                    if tail:
                        R = self.get_ring(count+len(tail))
                        J = R.ideal([liftR(p,R) for p in J.gens()])
                    R = J.ring()
                    p = liftR(v,R) + R.sum([liftR(w,R)*R.gen(self.nvarsx+count+wi)
                                for wi,w in enumerate(tail)])
                    # J is already B-fixed. Close the new generator under the
                    # finite-dimensional Lie action before the commutative GB.
                    # This avoids a costly two-sided GB with parameter variables.
                    return R.ideal(list(J.gens())+self.lie_orbit(p))


                if preset_choices.get(v.lm(),False) == False:
                    bp.set_max(v.lm(),0)
                    pr_st.append(' ')
                    for simplified in fixed_point(J,False):
                        for res in dfs(simplified):
                            yield res
                    pr_st.pop()
                    bp.set_max(v.lm(),1)

                if preset_choices.get(v.lm(),True):
                    bp.set_min(v.lm(),1)
                    pr_st.append('.')
                    for simplified in fixed_point(plus_cur(J)):
                        for res in dfs(simplified):
                            yield res
                    pr_st.pop()
                    bp.set_min(v.lm(),0)

            finally:
                chosen_vks.pop()
                while len(set_stack) > 0:
                    vk = set_stack.pop()
                    vkadd(vk)

        for initial in fixed_point(J):
            for candidate in dfs(initial):
                for simplified in fixed_point(candidate,gb_needed=False,do_square_tests=True):
                    yield simplified

    def lie_orbit(self,p):
        """A basis over the ground field of the raising orbit of p.

        Parameters are central and fixed by the Lie action. Their monomials
        are included in the vector-space coordinates; no parameter coefficient
        is ever inverted. Thus specializations, including zero, are preserved.
        """
        pivots = {}
        queue = [p]
        result = []
        while queue:
            q = queue.pop()
            while q and q.lm() in pivots:
                q -= q.monomial_coefficient(q.lm())*pivots[q.lm()]
            if not q:
                continue
            q /= q.monomial_coefficient(q.lm())
            pivots[q.lm()] = q
            result.append(q)
            queue.extend(self.raise_polynomial(q,x) for x in self.Bxs)
        return result

    def leading_terms_in_degrees(self,J,tms):
        """Include multiples of basis generators below each requested degree."""
        for p in J.gens():
            if not p:
                continue
            leading = self.lm(p,True)
            if leading.is_one():
                continue
            coefficient = p.coefficient(self.lm(p))
            for tm in tms:
                for multiple in self.leading_monomial_multiples(leading,tm):
                    yield multiple,coefficient

    def leading_monomial_multiples(self,leading,tm):
        difference = tuple(map(sub,tm,self.polynomial_tm(leading)))
        if any(degree < 0 for degree in difference):
            return ()
        if not any(difference):
            return (leading,)
        return tuple(leading*multiplier for multiplier in self.all_monomials(difference))

    def tm_dim(self, tm):
        return prod(binomial(d+t-1,t) for t,d in zip(tm,self.dims))

    def tm_dim_tperp(self, tm):
        if all(a <= b for a,b in zip(tm,self.Tdeg)):
            return sum(map(len,self.zero.get_vss(tm).values()))
        else:
            return self.tm_dim(tm)

    def tm_codim_tperp(self, tm):
        return self.tm_dim(tm) - self.tm_dim_tperp(tm)

    def tm_target_out(self, r, tm):
        return min(self.tm_dim_tperp(tm),r-self.tm_codim_tperp(tm))

    def polynomial_tm(self, p):
        if p.is_zero():
            return (0,)*len(self.Tdeg)
        e = p.exponents()[0]
        return tuple(sum(k for _,k in e[a:b].sparse_iter())
                for a,b in zip(self.vixs,self.vixs[1:]))

    def polynomial_weight(self, p):
        e = p.exponents()[0]
        if e.is_constant():
            return (0,)*self.vwts.nrows()
        return tuple(sum(k*self.vwts[:,xi] for xi,k in e.sparse_iter()).list())

    def all_monomials(self, tm, R=None):
        if R is None:
            R = self.get_ring()
        for y in cartesian_product([IntegerVectors(a,d)
                for a,d in zip(tm,self.dims) ]):
            yield R.prod(x**k for k,x in
                    zip((k for e in y for k in e),R.gens()) if k>0)

    def sum_ideals(self,Js,common_params=0):
        """Join families over shared parameters, renaming every fresh tail."""
        Js = tuple(Js)
        counts = [self.num_params(J) for J in Js]
        if (int(common_params) != common_params or common_params < 0 or
                any(count < common_params for count in counts)):
            raise ValueError('invalid shared parameter prefix')
        common_params = int(common_params)
        total = common_params + sum(count-common_params for count in counts)
        R = self.get_ring(total)
        gens = []
        offset = common_params
        for J,count in zip(Js,counts):
            fresh = count-common_params
            gens.extend([p(R.gens()[:self.nvarsx+common_params] +
                R.gens()[self.nvarsx+offset:self.nvarsx+offset+fresh])
                for p in J.gens()])
            offset += fresh
        assert offset == total
        return R.ideal(gens)

    def quick_simplify(self,JS,starti=0):
        J,S = JS
        count = self.num_params(J)
        assert count >= starti
        if count == 0:
            return (J,[J.ring().one()])

        # Parameters absent from every generator do not change the family of
        # ideals; specialize them to zero before compacting the parameter ring.
        tis = set()
        for p in J.gens():
            for e in p.exponents():
                for ti,_ in e[self.nvarsx:].sparse_iter():
                    tis.add(ti)
        J += [J.ring().gen(self.nvarsx+ti) for ti in set(range(starti,count)).difference(tis)]

        I,coerce = self.get_param_ideal(J)
        subs = list(I.ring().gens())
        for ti,t in enumerate(I.ring().gens()):
            if ti >= starti:
                subs[ti] = I.reduce(t)
        tis = set()
        for p in subs:
            for e in p.exponents():
                for ti,_ in e.sparse_iter():
                    tis.add(ti)
        assert all(i in tis for i in range(starti))
        tis = sorted(tis)
        ssubs = [I.ring().zero()]*I.ring().ngens()
        for j,ti in enumerate(tis):
            ssubs[ti] = I.ring().gen(j)
        subs = [t(*ssubs) for t in subs]

        R = self.get_ring(len(tis))
        S = [self.lift_param(R,I.reduce(coerce(s))(subs)) for s in S]
        S = [R.one()] + [s for s in S if not s.is_constant()]

        subs = list(R.gens()[:self.nvarsx]) + [self.lift_param(R,t) for t in subs]
        substitution = J.ring().hom(subs,R)
        Jg = [substitution(p) for p in J.gens()]
        Jg = [p for p in Jg if not p.is_zero()]
        J = R.ideal(Jg)
        return (J,S)

    def containing_leading_term_ideal(self,J):
        R = PolynomialRing(self.F,self.R0.gens()[:self.nvars])
        ltIub = []
        for p in J.gens():
            m = self.lm(p)
            if not m.is_constant():
                ltIub.append(m)
        return R.ideal(ltIub)

    def contained_leading_term_ideal(self,J):
        if self.num_params(J) == 0:
            return self.containing_leading_term_ideal(J)
        I,coerce = self.get_param_ideal(J)
        R = PolynomialRing(self.F,self.R0.gens()[:self.nvars])
        ltIlb = []
        for p in J.gens():
            m = self.lm(p)
            if not m.is_constant():
                t = p.coefficient(m)
                if 1 in I + coerce(t):
                    ltIlb.append(m(R.gens()+(R.zero(),)*(p.parent().ngens()-R.ngens())))
        return R.ideal(ltIlb)

    def trivially_contained_leading_term_ideal(self,J):
        R = PolynomialRing(self.F,self.R0.gens()[:self.nvars])
        ltIlb = []
        for p in J.gens():
            m = self.lm(p)
            if not m.is_constant():
                t = p.coefficient(m)
                if t.is_constant():
                    ltIlb.append(m(R.gens()+(R.zero(),)*(p.parent().ngens()-R.ngens())))
        return R.ideal(ltIlb)

    def codimension_bounds(self,J,total_degree):
        degrees = tuple(map(tuple,IntegerVectors(total_degree,len(self.dims))))
        J = J.ring().ideal(multigraded_groebner_basis(J,self.dims,degrees))
        ltIlb = self.contained_leading_term_ideal(J)
        ltIub = self.containing_leading_term_ideal(J)
        res = {tuple(tm): [0,0] for tm in IntegerVectors(total_degree,len(self.dims))}
        for m in ltIub.normal_basis(total_degree):
            res.setdefault(self.polynomial_tm(m),[0,0])[0] += 1
        for m in ltIlb.normal_basis(total_degree):
            res.setdefault(self.polynomial_tm(m),[0,0])[1] += 1
        return res,ltIlb,ltIub

    def apolar_to(self,J,tm,action = 'partial_derivative'):
        R = PolynomialRing(self.F,self.T.parent().gens()+tuple('t%d' % i for i in range(self.num_params(J))))
        def liftR(p):
            return p(R.gens()[:self.nvars] + (R.zero(),)*(self.nvarsx - self.nvars) + R.gens()[self.nvars:])
        ps = {}
        for m in self.all_monomials(tm,J.ring()):
            mr = J.reduce(m)
            if m == mr:
                ps[m] = ps.get(m,R.zero()) + liftR(m)
            else:
                while not mr.is_zero():
                    n = self.lm(mr)
                    t = mr.coefficient(n)
                    if action == 'partial_derivative':
                        ps[n] = ps.get(n, R.zero()) + liftR(t) * liftR(m) * prod(factorial(k) for _,k in n.exponents()[0].sparse_iter()) /\
                                    prod(factorial(k) for _,k in m.exponents()[0].sparse_iter())
                    elif action == 'divided_power':
                        ps[n] = ps.get(n, R.zero()) + liftR(t) * liftR(m)
                    else:
                        raise ValueError("action must be 'partial_derivative' or 'divided_power'")
                    mr -= n*t
        return list(ps.values())

    def ideal_constant_generators(self,J):
        core = self.R0.ideal([liftR(p,self.R0) for p in J.gens() if
               all(e[self.nvars:].is_constant() for e in p.exponents())])
        # A constant subcollection of a family basis need not itself be invariant.
        # Its raising closure is still contained in every fiber of a B-fixed J.
        core = self.borel_closure(core)
        return self.R0.ideal(core.groebner_basis(algorithm='libsingular:std'))

    def target_hilbert_series(self,r):
        ts = FractionField(PolynomialRing(QQ,'t',len(self.dims))).gens()
        # One-dimensional factors contribute a geometric series in all degrees.
        active = [i for i,d in enumerate(self.dims) if d > 1]
        hs = r/prod(1-ts[i] for i in active)
        for k in count():
            done = True
            for degrees in IntegerVectors(k,len(active)):
                tm = tuple(degrees[active.index(i)] if i in active else 0
                           for i in range(len(self.dims)))
                if self.tm_dim(tm) < r:
                    hs -= (r-self.tm_dim(tm))*prod(ts[i]**tm[i] for i in active)
                    done = False
            if done or not active:
                break
        return hs/prod(1-ts[i] for i,d in enumerate(self.dims) if d == 1)

    @cache
    def square_codimension_lower_bound(self,r,tm):
        """A certified lower bound for the generic value of dim(S/I^2)_tm.

        Evaluate values and first derivatives at explicit integral points on an
        affine chart. Their rank bounds the generic double-point Hilbert
        function from below, hence also dim(S/I^2) for any flat limit of general
        r-point ideals. Finite-field rank only lowers this characteristic-zero
        bound. The eventual length r*(1+dim X) is unsafe in small degrees.
        """
        if self.F.characteristic() != 0:
            raise NotImplementedError('square bounds currently require characteristic zero')
        if r == 0:
            return 0
        from random import Random
        field = GF(32003)
        rng = Random(0)
        coordinates = [i for j,d in enumerate(self.dims) if tm[j] > 0
                       for i in range(self.vixs[j]+1,self.vixs[j+1])]
        exponents = [tuple(e[i] for i in coordinates)
                     for m in self.all_monomials(tm) for e in m.exponents()]
        rows = []
        for _ in range(r):
            pt = [field(rng.randrange(1,32003)) for _ in coordinates]
            values = [prod(x**k for x,k in zip(pt,e)) for e in exponents]
            rows.append(values)
            rows.extend([[e[j]*v/pt[j] for e,v in zip(exponents,values)]
                         for j in range(len(coordinates))])
        return matrix(field,rows).rank()

    def target_hilbert_series_td(self,r):
        t = FractionField(PolynomialRing(QQ,'t')).gen()
        hs = self.target_hilbert_series(r)
        return hs((t,)*hs.parent().ngens())

    def multigraded_hilbert_series(self,monomial_ideal):
        """Preserve factor degrees when checking the stopping condition.

        Read Frobby's coefficient/exponent output directly: Sage 10.7's
        frobby.hilbert wrapper adds coefficients to monomials instead of
        multiplying them.
        """
        ts = FractionField(PolynomialRing(QQ,'t',len(self.dims))).gens()
        output = frobby('hilbert',input=frobby._ideal_to_string(monomial_ideal)).splitlines()
        nterms,ncolumns = map(int,output[0].split())
        if ncolumns != self.nvars+1:
            raise ValueError('unexpected Frobby Hilbert numerator format')
        numerator = 0
        for line in output[1:nterms+1]:
            coefficient,*exponents = map(int,line.split())
            numerator += coefficient*prod(t**sum(exponents[a:b]) for t,a,b in
                                          zip(ts,self.vixs,self.vixs[1:]))
        return numerator/prod((1-t)**d for t,d in zip(ts,self.dims))

    def Tperp(self):
        tms = [(0,)*i+(e+1,)+(0,)*(len(self.Tdeg)-i-1)
             for i,e in enumerate(self.Tdeg)]
        tms.extend(product(*[range(e+1) for e in self.Tdeg]))
        J = self.R0.ideal([v for tm in tms for vs in
                          self.zero.get_vss(tm).values() for v in vs])
        return self.R0.ideal(J.groebner_basis(algorithm='libsingular:std'))

    def bounded_tangent_space_equations(self, J, tms):
        """Experimental graded tangent matrix, with tangent in its right kernel.

        Parameter bases and scalar degree truncation need further work before
        using this as a family obstruction. See audit/DORMANT_CODE.txt.
        """
        count = self.num_params(J)
        J = J.ring().ideal([p for p in J.gens() if self.polynomial_tm(p) in tms])
        family = IdealFamily(self,J)
        deg = max(sum(tm) for tm in tms)
        from sage.libs.singular.option import opt,opt_ctx
        with opt_ctx:
            opt['deg_bound'] = self.nonparam_weight*(deg+1)-1
            syz = ff.syz(J)
            if syz[0].is_zero():
                syz = []
        degsyz = lambda s: next(tuple(map(lambda a,b: a+b, self.polynomial_tm(p), self.polynomial_tm(e)))
                      for p,e in zip(J.gens(),s) if not e.is_zero())
        syz = [(degsyz(s),s) for s in syz if degsyz(s) in tms]
        # Rows index syzygy coefficients; columns index generator images.
        vari = {(gi,m) : i for i,(gi,m) in enumerate((gi,m) for gi,g in enumerate(J.gens())
                                                     for m in family.normal_basis_tm(self.polynomial_tm(g)) ) }
        eqsi = {(si, m) : i for (i,(si,m)) in enumerate((si,m) for si,(tm,_) in enumerate(syz)
                                                             for m in family.normal_basis_tm(tm)) }
        R = self.F if count == 0 else PolynomialRing(self.F,'t',count,implementation='singular')
        Rsubs = (R.zero(),)*self.nvarsx+(R.gens() if R is not self.F else ())
        eqs = {}
        from sage.libs.singular.groebner_strategy import GroebnerStrategy
        Jn = GroebnerStrategy(J)
        for si,(tm,s) in enumerate(syz):
            for gi, e in s.dict().items():
                for m in family.normal_basis_tm(self.polynomial_tm(J.gen(gi))):
                    me = Jn.normal_form(liftR(m,J.ring())*e)
                    while not me.is_zero():
                        lm = self.lm(me)
                        t = me.coefficient(lm)
                        eqs[(eqsi[(si,lm)], vari[(gi,m)])] = t(Rsubs)
                        me -= t*lm
        return matrix(R,len(eqsi),len(vari),eqs)

    def bounded_Hom_complex0(self, J, tms=None, I=None, k=0):
        """Experimental degree-zero Hom complex of (J+B)/I into S/(J+B).

        B kills degrees outside the downset of tms; tms=None means B=0.
        I=None means I=0. For k=0 the left kernel is Hom; k=1 also gives
        Ext^1 as the next left kernel modulo the first row image.
        Parameter specialization and truncated syzygies remain experimental;
        this is not called by the certified search. See audit/DORMANT_CODE.txt.
        """
        count = self.num_params(J)
        tm_in = (lambda tm: True) if tms is None else (lambda tm: any( all(e<=f for e,f in zip(tm, tmh)) for tmh in tms))
        J = J.ring().ideal([p for p in J.gens() if tm_in(self.polynomial_tm(p))])
        family = IdealFamily(self,J)
        deg = None if tms is None else max(sum(tm) for tm in tms)
        Jflat,subs = family.forget_xs()
        from sage.libs.singular.option import opt,opt_ctx
        with opt_ctx:
            opt['deg_bound'] = 0 if tms is None else self.nonparam_weight*(deg+1)-1
            Jgens = ff.minbase(Jflat)
        Jgendegs = [self.polynomial_tm(e) for e in Jgens]
        def syz_deg(syz, edegs):
            assert not syz.is_zero()
            cur = None
            for f,edeg in zip(syz,edegs):
                if f != 0:
                    fdeg = tuple(map(add,self.polynomial_tm(f),edeg))
                    if cur is None:
                        cur = fdeg
                    else:
                        assert cur == fdeg
            return cur
        degs = [Jgendegs]
        with opt_ctx:
            opt['deg_bound'] = 0 if tms is None else self.nonparam_weight*(deg+1)-1
            opt['returnSB'] = False
            if I is None:
                rels = ff.syz(matrix(Jgens))
            else:
                rels = ff.modulo(Jgens, IdealFamily(self, I).forget_xs()[0] )
        rels = [c for c in rels if not c.is_zero() and tm_in(syz_deg(c,Jgendegs))]
        ms = [matrix(rels).T]
        degs.append([ syz_deg(c,Jgendegs) for c in rels ])

        for _ in range(k):
            with opt_ctx:
                opt['deg_bound'] = 0 if tms is None else self.nonparam_weight*(deg-min(sum(tm) for tm in degs[-2])+1)-1
                opt['returnSB'] = False
                rels = ff.syz(ms[-1])
            rels = [c for c in rels if not c.is_zero() and tm_in(syz_deg(c,degs[-1]))]
            ms.append(matrix(rels).T)
            degs.append([ syz_deg(c,degs[-1]) for c in rels ])
        ms = [m.apply_map(lambda e: e(subs), subs[0].parent()) for m in ms]

        @cache
        def canonical_index(m,tm):
            return family.normal_basis_tm(tm).index(m)

        R = self.F if count == 0 else PolynomialRing(self.F,'t',count,implementation='singular')
        Rsubs = (R.zero(),)*self.nvarsx+(R.gens() if R is not self.F else ())
        from sage.libs.singular.groebner_strategy import GroebnerStrategy
        Jn = GroebnerStrategy(J)
        def mult_mapT(e, tm_to, tm_from, row_offset, cur_col_offset, M):
            for mi,m in enumerate(family.normal_basis_tm(tm_from)):
                me = Jn.normal_form(liftR(m,J.ring())*e)
                while not me.is_zero():
                    lm = self.lm(me)
                    t = me.coefficient(lm)
                    M[ (row_offset + mi, cur_col_offset + canonical_index(lm,tm_to)) ] = t(Rsubs)
                    me -= t*lm

        out = []
        for m,dsr,dsc in zip(ms,degs,degs[1:]):
            if len(dsc) == 0:
                out.append(matrix(R, sum(len(family.normal_basis_tm(dr)) for dr in dsr), 0, sparse=True))
                continue
            M = {}
            row_offset = 0
            col_offset = None
            for dr,r in zip(dsr, m):
                cur_col_offset = 0
                for dc,e in zip(dsc, r):
                    mult_mapT(e,dc,dr,row_offset,cur_col_offset,M)
                    cur_col_offset += len(family.normal_basis_tm(dc))
                if col_offset is None:
                    col_offset = cur_col_offset
                else:
                    assert col_offset == cur_col_offset
                row_offset += len(family.normal_basis_tm(dr))
            out.append(matrix(R,row_offset,col_offset,M))
        return out


    def generic_codim(self,J,tm):
        """Diagnostic monomials absent from the tensor-leading ideal of a GB.

        Parameter factors are ignored. This need not describe every fiber of
        a reducible parameter family; see audit/DORMANT_CODE.txt.
        """
        msin = set()
        for p in J.gens():
            m = self.lm(p,True)
            if not m.is_constant(): # otherwise a defining equation of the family
                for n in self.all_monomials(map(sub,tm,self.polynomial_tm(m))):
                    msin.add(m*n)
        return [m for m in self.all_monomials(tm) if m not in msin]

class JDat:
    def __init__(self, ba, J):
        if not all(e[ba.nvars:].is_constant() for p in J.gens() for e in p.exponents()):
            raise ValueError('a frozen core must have coefficients in the ground field')
        self.ba = ba
        self.R = PolynomialRing(ba.F,ba.R0.gens()[:ba.nvars])
        converted = self.R.ideal([liftR(p,self.R) for p in J.gens()])
        basis = list(converted.groebner_basis(algorithm='libsingular:std'))
        self.J = self.R.ideal(basis)
        self.ltJ = self.R.ideal([p.lm() for p in basis])
        from sage.libs.singular.groebner_strategy import GroebnerStrategy
        reduction = GroebnerStrategy(self.J)
        for p in basis:
            if not p:
                continue
            if len({ba.polynomial_tm(m) for m in p.monomials()}) != 1:
                raise ValueError('the frozen core must be multigraded')
            if len({ba.polynomial_weight(m) for m in p.monomials()}) != 1:
                raise ValueError('the frozen core must be weight homogeneous')
            contraction = ba.T.parent().zero()
            for exponent,coefficient in p.dict().items():
                term = ba.T
                for i,k in exponent.sparse_iter():
                    for _ in range(k):
                        term = term.derivative(term.parent().gen(i))
                contraction += coefficient*term
            if contraction:
                raise ValueError('the frozen core must annihilate the tensor')
            if any(reduction.normal_form(ba.raise_polynomial(p,x)) for x in ba.Bxs):
                raise ValueError('the frozen core must be fixed by the raising operators')
        self.normal_basis = cache(self.normal_basis)
        self.get_vss = cache(self.get_vss)
        self.get_vs = cache(self.get_vs)
        self.get_poset = cache(self.get_poset)
        self.get_poset_info_for_search = cache(self.get_poset_info_for_search)
        self.get_quiver_representation = cache(self.get_quiver_representation)
        self.get_linear_program_except_r = cache(self.get_linear_program_except_r)
        self.get_core_square = cache(self.get_core_square)

    def normal_basis(self,d):
        return [liftR(m,self.ba.R0) for m in self.J.normal_basis(d)]

    def get_vss(self,tm):
        vs = self.normal_basis(sum(tm))
        vss = {}
        for v in vs:
            if self.ba.polynomial_tm(v) == tm:
                vss.setdefault(self.ba.polynomial_weight(v),[]).append(v)
        todel = []
        for wt in vss:
            vs = vss[wt]
            vs.sort(reverse=True)
            if all(a <= b for a,b in zip(tm,self.ba.Tdeg)): # restrict to Tperp
                ms = []
                msix = {}
                eqs = {}
                for vi,v in enumerate(vs):
                    Td = self.ba.T
                    for i,k in v.exponents()[0].sparse_iter():
                        for _ in range(k):
                            Td = Td.derivative(Td.parent().gen(i))
                    for m,c in Td.dict().items():
                        if m not in msix:
                            msix[m] = len(ms)
                            ms.append(m)
                        eqs[(msix[m], vi)] = c
                eqs = matrix(self.ba.F, len(ms), len(vs), eqs)
                K = eqs.right_kernel_matrix()
                vs = [sum(e*vs[i] for i,e in enumerate(r)) for r in K]
            vss[wt] = list(reversed(vs))
            if len(vss[wt]) == 0:
                todel.append(wt)
        for wt in todel:
            del vss[wt]
        return vss

    def get_vs(self, tm):
        vss = self.get_vss(tm)
        P = self.get_poset((),(tm,))
        return [vss[wt][i] for _,wt,i in P.linear_extension()]

    def get_poset(self, tms=(), tms_high_to_low=(), tms_low_to_high=()):
        vsix = {}
        lmtov = {}
        tms = tms + tms_high_to_low + tms_low_to_high
        g = DiGraph()
        for tm in tms:
            for wt,vs in self.get_vss(tm).items():
                for vi,v in enumerate(vs):
                    lmtov[v.lm()] = v
                    vk = (tm,wt,vi)
                    vsix[v] = vk
                    g.add_vertex(vk)
        for tm in tms:
            for vs in self.get_vss(tm).values():
                for x in self.ba.Bxs:
                    wi = 0
                    for v in vs:
                        vk = vsix[v]
                        w = liftR(self.J.reduce(liftR(self.ba.raise_polynomial(v,x),self.R)),self.ba.R0)
                        if w.is_zero():
                            continue
                        _,wt,wicur = vsix[lmtov[w.lm()]]
                        wi = max(wi,wicur)
                        for i in range(wi+1):
                            g.add_edge(vk,(tm,wt,i))
                        wilast = wi
        for tm in tms_high_to_low:
            for vs in self.get_vss(tm).values():
                for v,w in zip(vs,vs[1:]):
                    g.add_edge(vsix[w],vsix[v])
        for tm in tms_low_to_high:
            for vs in self.get_vss(tm).values():
                for v,w in zip(vs,vs[1:]):
                    g.add_edge(vsix[v],vsix[w])

        tmposet = Poset((tms,lambda a,b: all(i<=j for i,j in zip(a,b))))
        for tm,tmr in tmposet.cover_relations():
            for vs in self.get_vss(tm).values():
                for v in vs:
                    vk = vsix[v]
                    for m in self.ba.all_monomials(tuple(map(sub,tmr,tm))):
                        w = v*m
                        w = liftR(self.J.reduce(liftR(v*m,self.R)),self.ba.R0)
                        if w.is_zero():
                            continue
                        wk = vsix[lmtov[w.lm()]]
                        g.add_edge(vk,wk)

        return Poset(g)

    def get_poset_info_for_search(self, tms, tms_high_to_low = (), tms_low_to_high = ()):
        P = self.get_poset(tms,tms_high_to_low,tms_low_to_high)
        wkabove = {wk : [] for wk in P}
        vkbelowcnt = {wk : 0 for wk in P}
        for vk,wk in P.cover_relations():
            wkabove[vk].append(wk)
            vkbelowcnt[wk] += 1
        vkstart = set()
        for vk in P:
            if vkbelowcnt[vk] == 0:
                vkstart.add(vk)
        return vkstart,vkbelowcnt,wkabove

    def get_quiver_representation(self,tms,tmcs=()):
        Q = DiGraph(multiedges=True)
        P = Poset((tms+tmcs,lambda a,b: all(i<=j for i,j in zip(a,b))))
        for tm,tmr in P.cover_relations():
            for wt,vs in self.get_vss(tm).items():
                for m in self.ba.all_monomials(tuple(map(sub,tmr,tm))):
                    vms = [liftR(self.J.reduce(liftR(v*m,self.R)),self.ba.R0)
                            for v in vs]
                    if all(vm.is_zero() for vm in vms):
                        continue
                    wtup = self.ba.polynomial_weight(next(vm for vm in vms if not vm.is_zero()))
                    ws = self.get_vss(tmr)[wtup]
                    Q.add_edge((tm,wt),(tmr,wtup),get_matrix_for_submodule(ws,vms))
        for tm in tms:
            for wt,vs in self.get_vss(tm).items():
                for x in self.ba.Bxs:
                    xvs = [liftR(self.J.reduce(liftR(self.ba.raise_polynomial(v,x),self.R)),self.ba.R0)
                            for v in vs]
                    if all(xv.is_zero() for xv in xvs):
                        continue
                    wtup = self.ba.polynomial_weight(next(vm for vm in xvs if not vm.is_zero()))
                    Q.add_edge((tm,wt),(tm,wtup),get_matrix_for_submodule(self.get_vss(tm)[wtup],xvs))
        return Q

    def get_linear_program(self, r, tms, tmcs=(), relation_size_bound=oo, square_tests=(), search_bound=500):
        lp = self.get_linear_program_except_r(tms, tmcs, relation_size_bound,
                                              square_tests, search_bound)
        lp = copy(lp)

        for tm in tms + tmcs:
            lp.add_constraint(lp.sum(1-lp[v.lm()]
                    for vs in self.get_vss(tm).values() for v in vs) == self.ba.tm_target_out(r,tm))

        self.add_square_bounds(lp,r,square_tests)
        return lp

    def add_square_bounds(self,lp,r,square_tests):
        # Square pivots live in Ann(T), even when ordinary pivots live in
        # Ann(T)/K. There is no subtraction of the frozen core here.
        for tm in square_tests:
            lp.add_constraint(lp.sum(1-lp[(v.lm(),2)]
                    for vs in self.ba.zero.get_vss(tm).values() for v in vs) >=
                    self.ba.square_codimension_lower_bound(r,tm)-self.ba.tm_codim_tperp(tm))

    def get_core_square(self,square_tests):
        """The fixed K^2, cached only for a requested degree downset."""
        if self.J.is_zero():
            return self.J
        return square(self.ba,self.J,square_tests)

    def add_square_constraints(self,lp,tms,tmcs,square_tests,
                               relation_size_bound=oo,search_bound=500):
        if not square_tests:
            return {}
        from square_cuts import add_square_constraints
        return add_square_constraints(lp,self,tms,tmcs,square_tests,
            flag_generator=get_flag_inequalities2,
            relation_size_bound=relation_size_bound,search_bound=search_bound,
            core_square=self.get_core_square(tuple(square_tests)))

    def get_linear_program3(self, r, tms, tmcs=(), relation_size_bound=oo, square_tests=(), search_bound=500):
        """Experimental rank-variable relaxation, unused by certified searches.

        Dimension saturation is incomplete and square bounds require a fixed
        rank. The argument r chooses the constant branches of the relaxation;
        see audit/DORMANT_CODE.txt before using this for a rank bound.
        """
        if square_tests:
            raise NotImplementedError('square tests require a fixed rank')
        lp = copy(self.get_linear_program_except_r(tms,tmcs,relation_size_bound,(),search_bound))
        lp.set_integer(lp['r'])
        lp.set_min(lp['r'],0.0)
        lp.set_max(lp['r'],None)
        lp.set_objective(-lp['r'])
        for tm in tms + tmcs:
            lp.add_constraint(lp.sum(1-lp[v.lm()] for v in self.get_vs(tm)) ==
                              (0 if r-self.ba.tm_codim_tperp(tm) < 0 else
                               lp['r']-self.ba.tm_codim_tperp(tm)))
        return lp

    def get_linear_program_except_r(self, tms, tmcs=(), relation_size_bound=oo, square_tests=(), search_bound=500):
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())

        constraints = SetSystem()
        nconstraints = 0
        from operator import concat
        def add_constraint(rowvks,colvks,kerdim,deduplp=None):
            assert kerdim <= len(colvks)
            if len(colvks) == kerdim:
                return False
            S = [('r',vk) for vk in rowvks]+[('c',vk) for vk in colvks]
            for Ss,ciks in constraints.iter_unions(S):
                rowvks1 = []
                colvks1 = []
                for tag,vk in reduce(concat,Ss):
                    if tag == 'r':
                        rowvks1.append(vk)
                    else:
                        colvks1.append(vk)
                if kerdim-len(colvks) >= sum(kerdim1 for _,kerdim1 in ciks)-len(colvks1):
                    # this condition is one we have added plus conditions
                    # x <= 1 or 0 <= x
                    return False
            if deduplp is not None:
                from sage.numerical.mip import MIPSolverException
                cc = deduplp.sum(deduplp[self.get_vss(tm)[wt][i].lm()] for tm,wt,i in rowvks) + kerdim - \
                     deduplp.sum(deduplp[self.get_vss(tm)[wt][i].lm()] for tm,wt,i in colvks)
                deduplp.set_objective(cc)
                deduplp.set_min(deduplp.default_variable(),0)
                deduplp.set_max(deduplp.default_variable(),1)
                s = deduplp.solve()
                deduplp.set_objective(0)
                if s >= -1e-9:
                    return False
                deduplp.add_constraint(cc >= 0)
            prows = [self.get_vss(tm)[wt][i] for tm,wt,i in rowvks]
            pcols = [self.get_vss(tm)[wt][i] for tm,wt,i in colvks]
            if len(prows) > 1:
                print(prows,pcols,kerdim)
            nonlocal nconstraints
            constraints.add_set(S, (nconstraints,kerdim))
            nconstraints += 1
            lp.add_constraint(lp.sum(lp[self.get_vss(tm)[wt][i].lm()]
                                         for tm,wt,i in colvks)
                             <= lp.sum(lp[self.get_vss(tm)[wt][i].lm()]
                                         for tm,wt,i in rowvks) + kerdim)
            return True

        def relation_size_bound_ncols(ncols):
            if 2**ncols <= search_bound:
                bound = ncols
            else:
                cur = 0
                for bound in count():
                    cur += binomial(ncols,bound)
                    if cur > search_bound:
                        bound -= 1
                        break
            bound = min(max(bound,1),relation_size_bound)
            return bound

        def arrow_copy_chains(es):
            # Concatenated matrices have one flag per arrow copy, even when
            # several arrows have the same source (or dual source) vertex.
            graph = DiGraph()
            offset = 0
            for (tm,wt),_ in es:
                size = len(self.get_vss(tm)[wt])
                graph.add_vertices(range(offset,offset+size))
                graph.add_edges((offset+i,offset+i+1) for i in range(size-1))
                offset += size
            return graph

        Q = self.get_quiver_representation(tms,tmcs)
        for alpha in Q.vertices(sort=True):
            print(alpha)
            es = [(beta,m) for beta,_,m in Q.incoming_edges(alpha)]
            if len(es) > 0:
                colvks = [(tm,wt,i) for (tm,wt),m in es for i in range(len(self.get_vss(tm)[wt]))]
                rowvks = [alpha+(i,) for i in range(len(self.get_vss(alpha[0])[alpha[1]]))]
                g = arrow_copy_chains(es)
                M = block_matrix([[m for _,m in es]])
                deduplp = MixedIntegerLinearProgram(solver='SCIP',maximization=False)
                for rows,cols in sorted(get_flag_inequalities2(M,g,relation_size_bound=relation_size_bound_ncols(M.ncols())),key=lambda f: len(f[0])):
                    rowvkscur = [rowvks[i] for i in rows]
                    colvkscur = [colvks[j] for j in cols]
                    add_constraint(rowvkscur, colvkscur, 0, deduplp)
            es = [(beta,m) for _,beta,m in Q.outgoing_edges(alpha)]
            if len(es) > 0:
                colvks = [(tm,wt,i) for (tm,wt),m in es for i in range(len(self.get_vss(tm)[wt])-1,-1,-1)]
                rowvks = [alpha+(i,) for i in range(len(self.get_vss(alpha[0])[alpha[1]])-1,-1,-1)]
                g = arrow_copy_chains(es)
                M = block_matrix([[m.T[::-1,::-1] for _,m in es]])
                deduplp = MixedIntegerLinearProgram(solver='SCIP',maximization=False)
                for rows,cols in sorted(get_flag_inequalities2(M,g,relation_size_bound=relation_size_bound_ncols(M.ncols())),key=lambda f: len(f[0])):
                    rowvkscur = [rowvks[i] for i in rows]
                    colvkscur = [colvks[j] for j in cols]
                    add_constraint(colvkscur, rowvkscur, 0, deduplp)

        if square_tests:
            self.add_square_constraints(lp,tms,tmcs,square_tests,
                                        relation_size_bound,search_bound)

        return lp

class IdealFamily:
    """Cached quotient-basis helpers for an ideal over its parameter ring."""
    def __init__(self, ba, J):
        self.J = J
        self.ba = ba
        self.ltI = cache(self.ltI)
        self.normal_basis = cache(self.normal_basis)
        self.normal_basis_tm = cache(self.normal_basis_tm)

    def ltI(self):
        return self.ba.trivially_contained_leading_term_ideal(self.J)

    def normal_basis(self, deg):
        return [liftR(m,self.ba.R0) for m in self.ltI().normal_basis(deg)]

    def normal_basis_tm(self, tm):
        return [m for m in self.normal_basis(sum(tm)) if self.ba.polynomial_tm(m) == tm]

    def forget_xs(self,simple_weights=False):
        """Compatibility view: all computation rings are now commutative."""
        if not simple_weights:
            return self.J,self.J.ring().gens()
        assert self.ba.num_params(self.J) == 0
        R = PolynomialRing(self.ba.F,self.J.ring().variable_names()[:self.ba.nvars],
                           order='degrevlex')
        substitutions = R.gens()+(R.zero(),)*(self.J.ring().ngens()-self.ba.nvars)
        return R.ideal([p(substitutions) for p in self.J.gens()]),self.J.ring().gens()[:self.ba.nvars]

@cache
def _ring_lift(source,R):
    return source.hom(R.gens()[:source.ngens()]+(R.zero(),)*(source.ngens()-R.ngens()),R)

def liftR(p,R):
    if p.parent() is R:
        return p
    if p.is_zero():
        return R.zero()
    return _ring_lift(p.parent(),R)(p)

def emultiset(p):
    return [xi for xi,e in p.exponents()[0].sparse_iter() for _ in range(e)]

def get_matrix_for_submodule(qs,ps):
    """Column coordinates of ps in the independent basis qs."""
    ms = []
    mdict = {}
    A = {}
    for pi,p in enumerate(ps):
        for m in p.monomials():
            if m not in mdict:
                mdict[m] = len(ms)
                ms.append(m)
            A[(mdict[m],pi)] = p.monomial_coefficient(m)
    B = {}
    for pi,p in enumerate(qs):
        for m in p.monomials():
            if m not in mdict:
                mdict[m] = len(ms)
                ms.append(m)
            B[(mdict[m],pi)] = p.monomial_coefficient(m)
    A = matrix(ps[0].base_ring(),len(ms),len(ps),A)
    B = matrix(ps[0].base_ring(),len(ms),len(qs),B)
    return B.dense_matrix().solve_right(A)

def basis_of_lie_algebra(xs):
    n = xs[0].dimensions()[0]
    F = xs[0].base_ring()
    B = copy(xs)
    Q = copy(xs)
    have = matrix(F,len(B),n*n,[x.list() for x in xs],sparse=True)
    have.echelonize()
    assert have.rank() == have.nrows()
    while len(Q) > 0:
        y = Q.pop()
        for x in xs:
            z = x*y-y*x
            havez = block_matrix([[have],[matrix(z.list(),sparse=True)]])
            havez.echelonize()
            if havez.rank() > have.nrows():
                have = havez
                B.append(z)
                Q.append(z)
    return B

def irrelevant_tm_generators(tms):
    R = PolynomialRing(QQ,'x',len(tms[0]))
    Is = [R.ideal([t**(e+1) for e,t in zip(tm,R.gens())]) for tm in tms]
    I = Is[0].intersection(*Is[1:])
    return [tuple(m.exponents()[0]) for m in I.gens()]

def write_JS(J,S,f):
    import json
    print ('writing %s' %f)
    with open(f,'w') as stream:
        # The ambient ring is part of the family, even when some shared
        # parameters do not occur in any equation or generator.
        stream.write('# bapolar-ring: '+json.dumps(J.ring().variable_names())+'\n')
        for s in S:
            stream.write(str(s)+'\n')
        stream.write('\n')
        for p in J.gens():
            stream.write(str(p)+'\n')

def read_JS(ba,f):
    import json
    import re
    with open(f) as stream:
        text = stream.read()
    header = '# bapolar-ring: '
    if text.startswith(header):
        line,_,text = text.partition('\n')
        names = json.loads(line[len(header):])
        if (not isinstance(names,list) or len(names) < ba.nvars or
                not all(isinstance(name,str) for name in names) or
                len(set(names)) != len(names)):
            raise ValueError('invalid saved family ring')
        R = ba.get_ring(len(names)-ba.nvars)
        locals = dict(zip(names,R.gens()))
    else:
        # Historical files had no ring metadata. Their only available
        # parameter count is the largest occurring t-index, as before.
        indices = re.findall(r'\bt([0-9]+)\b',text)
        count = 0 if not indices else max(map(int,indices))+1
        R = ba.get_ring(count)
        locals = {str(x):x for x in R.gens()}
    f = text.split('\n')
    S = []
    J = []
    inS = True
    for l in f:
        if len(l) == 0:
            inS = False
            continue
        if inS:
            S.append(R(sage_eval(l,locals=locals)))
        else:
            J.append(R(sage_eval(l,locals=locals)))
    return R.ideal(J),S

def square(ba,J,tms=None):
    if J.is_zero():
        return J
    gs = {}
    JJ = []
    seen = set()
    for p in J.gens():
        if p in seen:
            continue
        seen.add(p)
        if not ba.lm(p).is_constant():
            gs.setdefault(ba.polynomial_tm(p),[]).append(p)
        else:
            JJ.append(p)
    from operator import add
    for (tm1,ps1),(tm2,ps2) in combinations_with_replacement(gs.items(), 2):
        if tms is None or any(all(a+b <= c for a,b,c in zip(tm1,tm2,tm)) for tm in tms):
            pairs = combinations_with_replacement(ps1,2) if tm1 == tm2 else product(ps1,ps2)
            for e,f in pairs:
                JJ.append(e*f)
    JJ = J.ring().ideal(JJ)
    if tms is None:
        return J.ring().ideal(JJ.groebner_basis(algorithm='libsingular:std'))
    # Include all smaller product degrees, but never expand outside the
    # downward closure of the requested square tests.
    degrees = tuple(tms) or ((0,)*len(ba.dims),)
    return J.ring().ideal(multigraded_groebner_basis(JJ,ba.dims,degrees,
                                                  preserve_outside=False))

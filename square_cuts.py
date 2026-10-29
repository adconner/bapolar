"""Necessary square-ideal cuts with an arbitrary fixed apolar core.

Ordinary source coordinates belong to Ann(T)/K.  Their normal-form lifts
give a fixed linear section into Ann(T), and are actual elements of I when
their classes belong to I/K.  Square target coordinates always belong to
the ambient Ann(T), never its quotient by K.  Thus all three summands
K^2, K*s(I/K), and s(I/K)^2 are represented without losing core terms.
"""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from time import perf_counter

from sage.all import DiGraph, binomial, block_matrix, matrix, oo


def _coordinates(field, basis, polynomials):
    """The column matrix of polynomials in an independent ambient basis."""
    monomials = {}
    for p in tuple(basis)+tuple(polynomials):
        for m in p.monomials():
            if m not in monomials:
                monomials[m] = len(monomials)
    def coefficients(ps):
        return matrix(field, len(monomials), len(ps),
            {(monomials[m], j): c for j, p in enumerate(ps)
             for m, c in zip(p.monomials(), p.coefficients())})
    return coefficients(basis).dense_matrix().solve_right(coefficients(polynomials))


def add_square_constraints(lp, data, tms, tmcs, square_tests, *,
                           flag_generator, relation_size_bound=oo,
                           search_bound=500, core_square=None):
    """Add sound static cuts and return JSON-compatible construction statistics.

    All leading-product implications are retained.  ``search_bound`` and
    ``relation_size_bound`` only restrict the more expensive flag relations.
    A supplied ``core_square`` must have the actual leading ideal of K^2 in
    the downward closure of ``square_tests`` (the caller caches this GB).
    """
    started = perf_counter()
    stats = Counter()
    ba, field, ring = data.ba, data.ba.F, data.ba.R0
    degrees = tuple(dict.fromkeys(tuple(tm) for tm in square_tests))
    source_degrees = tuple(dict.fromkeys(tuple(tm) for tm in tuple(tms)+tuple(tmcs)))
    if not degrees:
        return dict(seconds=0.0, constraints=0)
    if not field.is_field() or not field.is_exact():
        raise ValueError('square cuts require an exact coefficient field')

    sources = {(tm, wt): tuple(ring(p) for p in basis)
               for tm in source_degrees for wt, basis in data.get_vss(tm).items()}
    targets = {(tm, wt): tuple(ring(p) for p in basis)
               for tm in degrees for wt, basis in ba.zero.get_vss(tm).items()}
    source_keys = {p.lm() for basis in sources.values() for p in basis}
    source_keys_by_degree = {
        tm: tuple(sorted(p.lm() for (degree, wt), basis in sources.items()
                         if degree == tm for p in basis))
        for tm in source_degrees}
    target_keys = {p.lm() for basis in targets.values() for p in basis}
    target_by_degree = {tm: {p.lm() for (degree, wt), basis in targets.items()
                             if degree == tm for p in basis} for tm in degrees}
    for key in source_keys:
        lp[key]
    for key in target_keys:
        lp[key, 2]
    stats['source_pivots'] = len(source_keys)
    stats['square_pivots'] = len(target_keys)
    seen = set()

    def constraint(expression, lower=None, upper=None, kind='other'):
        signature = tuple(sorted(expression.dict().items())), lower, upper
        if signature in seen:
            return
        seen.add(signature)
        # Keeping a constant contradiction matters when a fixed core alone
        # exceeds a square Hilbert bound; do not drop constant expressions.
        lp.add_constraint(expression, min=lower, max=upper)
        stats['constraints'] += 1
        stats[kind+'_constraints'] += 1

    def square_variable(m):
        if m not in target_keys:
            raise ValueError('square leading monomial lies outside Ann(T)')
        return lp[m, 2]

    conjunctions = {}
    def conjunction(a, b):
        if a == b:
            return lp[a]
        pair = tuple(sorted((a, b)))
        if pair not in conjunctions:
            c = lp['square_product', pair]
            constraint(c-lp[a], upper=0, kind='conjunction')
            constraint(c-lp[b], upper=0, kind='conjunction')
            constraint(c-lp[a]-lp[b], lower=-1, kind='conjunction')
            conjunctions[pair] = c
        return conjunctions[pair]

    def product_implications(leading, expression, kind):
        for tm in degrees:
            for multiple in ba.leading_monomial_multiples(leading, tm):
                constraint(square_variable(ring(multiple))-expression,
                           lower=0, kind=kind)

    def reaches_target(degree):
        return any(all(a <= b for a, b in zip(degree, target))
                   for target in degrees)

    core = tuple(ring(p) for p in data.J.gens() if p)
    if core_square is None:
        if core:
            # A full GB is a safe fallback for stand-alone callers.  The
            # search supplies its cached multigraded truncated square GB.
            core_square = ring.ideal(core)**2
            core_square = ring.ideal(core_square.groebner_basis(algorithm='libsingular:std'))
        else:
            core_square = ring.ideal([])
    core_components = defaultdict(dict)
    for p in core_square.gens():
        if p:
            p = ring(p)
            leading = p.lm()
            for tm in degrees:
                for multiple in ba.leading_monomial_multiples(leading, tm):
                    multiple = ring(multiple)
                    constraint(square_variable(multiple)-1, lower=0, kind='core_square')
                    # One GB multiple for each distinct leading monomial
                    # is a basis of the actual homogeneous K^2 component.
                    component = core_components[tm, ba.polynomial_weight(multiple)]
                    if multiple not in component:
                        component[multiple] = p*(multiple//leading)
    for p in core:
        pdegree = ba.polynomial_tm(p)
        for tm, keys in source_keys_by_degree.items():
            if not reaches_target(tuple(a+b for a, b in zip(pdegree, tm))):
                continue
            for key in keys:
                product_implications(p.lm()*key, lp[key], 'mixed_product')
    for (left, A), (right, B) in combinations_with_replacement(
            source_keys_by_degree.items(), 2):
        if not reaches_target(tuple(a+b for a, b in zip(left, right))):
            continue
        pairs = combinations_with_replacement(A, 2) if left == right else product(A, B)
        for a, b in pairs:
            # A direct quadratic inequality avoids introducing conjunction
            # variables for products used only by these cheap cuts.
            expression = lp[a] if a == b else lp[a]+lp[b]-1
            product_implications(a*b, expression, 'source_product')

    # I^2 is an ideal and I^2 is contained in I.  At a modeled ordinary
    # degree, in(K) already has ambient ordinary pivot one; all remaining
    # ambient leading monomials use exactly the quotient pivot variable.
    for tm in degrees:
        if tm in source_degrees:
            for key in target_by_degree[tm]:
                if data.ltJ.reduce(key) != 0:
                    if key not in source_keys:
                        raise ValueError('ambient/quotient pivot complements disagree')
                    constraint(lp[key, 2]-lp[key], upper=0, kind='containment')
        for key in target_by_degree[tm]:
            for target_tm in degrees:
                if tm == target_tm:
                    continue
                for multiple in ba.leading_monomial_multiples(key, target_tm):
                    constraint(square_variable(ring(multiple))-lp[key, 2],
                               lower=0, kind='square_multiple')

    def relation_bound(ncols):
        if 2**ncols <= search_bound:
            bound = ncols
        else:
            total, bound = 1, 0
            while bound < ncols:
                total += binomial(ncols, bound+1)
                if total > search_bound:
                    break
                bound += 1
        return min(max(bound, 1), relation_size_bound)

    core_coordinates = {}

    def add_family(target, blocks, kind):
        """Each block owns its own flag graph, including repeated sources."""
        if not blocks:
            return
        basis = targets.get(target, ())
        matrices, expressions, graph = [], [], DiGraph()
        offset = 0
        for polynomials, column_expressions, edges in blocks:
            if not polynomials:
                continue
            matrices.append(_coordinates(field, basis, polynomials))
            expressions.extend(column_expressions)
            graph.add_vertices(range(offset, offset+len(polynomials)))
            graph.add_edges((offset+i, offset+j) for i, j in edges)
            offset += len(polynomials)
        if not matrices:
            return
        M = block_matrix([matrices])
        row_expressions = [lp[p.lm(), 2] for p in basis]
        stats[kind+'_families'] += 1
        stats[kind+'_columns'] += M.ncols()
        # Rank-nullity applies modulo the KNOWN subspace C=(K^2)_target:
        # dim I^2 >= selected_source_dim - ncols(M) + rank([C | M]).
        # Dropping unselected columns loses at most one rank per column.
        # This includes the old rank(M) inequality and also counts fixed
        # core contributions that do not lie in the full map image.
        C = core_components.get(target)
        if C:
            if target not in core_coordinates:
                core_coordinates[target] = _coordinates(field, basis, tuple(C.values()))
                stats['core_component_columns'] += len(C)
            rank = M.augment(core_coordinates[target]).rank()
            stats['core_augmented_rank_families'] += 1
        else:
            rank = M.rank()
        constraint(lp.sum(row_expressions)-lp.sum(expressions),
                   lower=rank-M.ncols(), kind=kind+'_rank')
        for rows, cols in flag_generator(M, graph,
                                         relation_size_bound=relation_bound(M.ncols())):
            constraint(lp.sum(row_expressions[i] for i in rows)-
                       lp.sum(expressions[j] for j in cols), lower=0, kind=kind+'_flag')

    # A fixed core polynomial times a chosen quotient section is a linear
    # map into the ambient square component.  Multipliers account for core
    # generators whose degrees lie strictly below a requested test degree.
    mixed = defaultdict(list)
    for p in core:
        pdegree = ba.polynomial_tm(p)
        for (tm, wt), basis in sources.items():
            for target_tm in degrees:
                difference = tuple(c-a-b for a, b, c in zip(pdegree, tm, target_tm))
                if any(d < 0 for d in difference):
                    continue
                for multiplier in ba.all_monomials(difference):
                    factor = p*multiplier
                    target_weight = tuple(a+b for a, b in zip(wt, ba.polynomial_weight(factor)))
                    mixed[target_tm, target_weight].append((
                        tuple(factor*q for q in basis), tuple(lp[q.lm()] for q in basis),
                        tuple((i, i+1) for i in range(len(basis)-1))))
    for target, blocks in sorted(mixed.items()):
        add_family(target, blocks, 'mixed')

    # On U tensor V (or Sym^2 U), the pivot bits are the pairwise products
    # of the source pivot bits.  Product-poset flags encode this necessary
    # incidence condition without introducing any chart coefficients.
    bilinear = defaultdict(list)
    source_items = sorted(sources.items())
    for (left, A), (right, B) in combinations_with_replacement(source_items, 2):
        target_tm = tuple(a+b for a, b in zip(left[0], right[0]))
        if target_tm not in degrees:
            continue
        target_weight = tuple(a+b for a, b in zip(left[1], right[1]))
        indices = (list(combinations_with_replacement(range(len(A)), 2)) if left == right
                   else list(product(range(len(A)), range(len(B)))))
        index = {pair: i for i, pair in enumerate(indices)}
        edges = []
        for i, j in indices:
            for pair in ((i+1, j), (i, j+1)):
                if pair in index:
                    edges.append((index[i, j], index[pair]))
        bilinear[target_tm, target_weight].append((
            tuple(A[i]*B[j] for i, j in indices),
            tuple(conjunction(A[i].lm(), B[j].lm()) for i, j in indices), tuple(edges)))
    for target, blocks in sorted(bilinear.items()):
        add_family(target, blocks, 'bilinear')

    stats['conjunctions'] = len(conjunctions)
    stats['seconds'] = perf_counter()-started
    return dict(stats)

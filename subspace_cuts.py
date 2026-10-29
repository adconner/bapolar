"""Bounded necessary intersection-dimension constraints for ordinary apolarity.

All spaces live in the actual quotient weight spaces supplied by ``JDat``.
Additional variables describe dim(U_v intersect S), never chart coefficients.
The construction is a relaxation: exhausting a budget only omits constraints.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
from time import perf_counter

from sage.all import VectorSpace


def _key(space):
    return tuple(tuple(row) for row in space.basis_matrix())


@dataclass
class SubspaceConstraintResult:
    statistics: dict
    subspaces: dict
    expressions: dict
    integer_variables: dict


def add_subspace_constraints(lp, data, tms, tmcs=(), budget=16, *, quiver=None):
    """Add necessary constraints and return spaces, expressions and statistics.

    ``budget`` caps the TOTAL number of additional subspaces beyond the
    coordinate prefixes. Prefix dimensions use sums of existing default pivot
    variables; every new variable belongs to a separate integer family.
    Only exact field arithmetic is accepted. Maps use column-vector matrices.

    The optional ``quiver`` may contain additional globally implied arrows.
    Its maps must preserve every actual subrepresentation under consideration.
    """
    if int(budget) != budget or budget < 0:
        raise ValueError('subspace budget must be a nonnegative integer')
    budget = int(budget)
    started = perf_counter()
    stats = Counter()
    result = SubspaceConstraintResult({}, {}, {}, {})
    if not budget:
        result.statistics = dict(extra_spaces=0, constraints=0, seconds=0.0)
        return result
    F = data.ba.F
    if not F.is_field() or not F.is_exact():
        raise ValueError('subspace cuts require an exact coefficient field')
    vertices = {}
    for degree in tuple(tms)+tuple(tmcs):
        for weight, basis in data.get_vss(degree).items():
            vertices[degree, weight] = tuple(p.lm() for p in basis)
    default_keys = set(lp.default_variable().keys())
    if any(key not in default_keys for keys in vertices.values() for key in keys):
        raise ValueError('all pivot variables must exist before adding subspace cuts')
    spaces = {v: {} for v in vertices}
    ambient = {v: VectorSpace(F, len(keys)) for v, keys in vertices.items()}
    dimension = lp.new_variable(integer=True, nonnegative=True)

    def add_space(v, S, flag_expression=None):
        if S.degree() != len(vertices[v]):
            raise ValueError('subspace has the wrong ambient dimension')
        key = _key(S)
        if key in spaces[v]:
            return spaces[v][key]
        if flag_expression is None and stats['extra_spaces'] >= budget:
            stats['space_budget_skips'] += 1
            return None
        ident = v, len(spaces[v])
        if flag_expression is None:
            expr = dimension[ident]
            lp.set_max(expr, S.dimension())
            result.integer_variables[ident] = expr
            stats['extra_spaces'] += 1
        else:
            expr = flag_expression
        spaces[v][key] = ident
        result.subspaces[ident] = S
        result.expressions[ident] = expr
        return ident

    bottom, top = {}, {}
    for v in sorted(vertices):
        E = ambient[v]
        for i in range(E.dimension()+1):
            ident = add_space(v, E.subspace(E.basis()[:i]),
                              lp.sum(lp[key] for key in vertices[v][:i]))
            if i == 0:
                bottom[v] = ident
            if i == E.dimension():
                top[v] = ident
    parallel_statistics = None
    if quiver is None:
        quiver = data.get_quiver_representation(tuple(tms), tuple(tmcs))
        # Add implied maps only on a private copy. Changing the eager/lazy
        # stars themselves could weaken their existing generation budgets.
        from quiver_maps import augmented_parallel_quiver
        quiver, parallel_statistics = augmented_parallel_quiver(quiver, max_new=budget)
    arrows = []
    incoming, outgoing = defaultdict(list), defaultdict(list)
    for v, w, A in sorted(quiver.edges(sort=False), key=lambda e: (repr(e[0]), repr(e[1]), repr(e[2]))):
        if v not in vertices or w not in vertices:
            raise ValueError('quiver vertex is outside the requested components')
        if A.dimensions() != (len(vertices[w]), len(vertices[v])):
            raise ValueError('quiver map has the wrong dimensions')
        if A.base_ring() != F:
            raise ValueError('quiver maps must use the quotient coefficient field')
        index = len(arrows)
        kernel, image = A.right_kernel(), A.column_space()
        arrows.append((v, w, A, kernel, image))
        incoming[w].append(index)
        outgoing[v].append(index)
    stats['arrows'] = len(arrows)

    # Generation-zero spaces take priority over recursive transports. Spend
    # the global budget first at larger, more highly connected weight spaces.
    joint_image_spaces, joint_kernel_spaces = {}, {}
    seeds = []
    for v in sorted(vertices):
        if incoming[v]:
            S = ambient[v].zero_subspace()
            for i in incoming[v]:
                S += arrows[i][4]
            joint_image_spaces[v] = S
            seeds.append((v, S, 0))
        if outgoing[v]:
            S = ambient[v]
            for i in outgoing[v]:
                S = S.intersection(arrows[i][3])
            joint_kernel_spaces[v] = S
            seeds.append((v, S, 0))
    for v, w, A, kernel, image in arrows:
        seeds.extend(((v, kernel, 1), (w, image, 1)))
    seeds.sort(key=lambda item: (-len(vertices[item[0]]),
               -len(incoming[item[0]])-len(outgoing[item[0]]), item[2],
               repr(item[0]), item[1].dimension(), repr(_key(item[1]))))
    for v, S, _ in seeds:
        add_space(v, S)
    joint_images = {v: spaces[v].get(_key(S)) for v, S in joint_image_spaces.items()}
    joint_kernels = {v: spaces[v].get(_key(S)) for v, S in joint_kernel_spaces.items()}

    preimages = defaultdict(dict)
    source_transfers = []

    def remember_preimage(index, target_id):
        v, w, A, kernel, image = arrows[index]
        if target_id in preimages[index]:
            return preimages[index][target_id]
        T = result.subspaces[target_id]
        if target_id == bottom[w]:
            S = kernel
        elif target_id == top[w]:
            S = ambient[v]
        elif T == image:
            S = ambient[v]
        else:
            S = (T.basis_matrix().right_kernel_matrix()*A).right_kernel()
        ident = add_space(v, S)
        if ident is not None:
            preimages[index][target_id] = ident
        return ident

    # Universal rank-nullity cases need no transport search budget.
    for i, (v, w, A, kernel, image) in enumerate(arrows):
        remember_preimage(i, bottom[w])
        remember_preimage(i, top[w])
        image_id = spaces[w].get(_key(image))
        if image_id is not None:
            remember_preimage(i, image_id)

    # A single bounded transport pass. Do not close recursively under its own
    # new preimages/images: that closure can be infinite over QQ.
    snapshots = {v: tuple(ids.values()) for v, ids in spaces.items()}
    transport_limit = max(8, 8*budget)
    for i, (v, w, A, kernel, image) in enumerate(arrows):
        for target_id in snapshots[w]:
            if stats['transport_tests'] >= transport_limit:
                break
            if target_id in preimages[i]:
                continue
            stats['transport_tests'] += 1
            remember_preimage(i, target_id)
        for source_id in snapshots[v]:
            if stats['transport_tests'] >= transport_limit:
                break
            if source_id in (bottom[v], top[v]):
                continue
            stats['transport_tests'] += 1
            S = result.subspaces[source_id]
            image_id = add_space(w, (A*S.basis_matrix().T).column_space())
            kernel_id = add_space(v, S.intersection(kernel))
            if image_id is not None and kernel_id is not None:
                source_transfers.append((source_id, kernel_id, image_id))

    lattice = []
    pair_limit = max(8, 8*budget)
    snapshots = {v: tuple(ids.values()) for v, ids in spaces.items()}
    for v in sorted(vertices):
        for a, b in combinations(snapshots[v], 2):
            if a not in result.integer_variables and b not in result.integer_variables:
                continue
            if stats['pair_tests'] >= pair_limit:
                break
            stats['pair_tests'] += 1
            S, T = result.subspaces[a], result.subspaces[b]
            if S.is_subspace(T) or T.is_subspace(S):
                continue
            meet = add_space(v, S.intersection(T))
            join = add_space(v, S+T)
            if meet is not None and join is not None:
                lattice.append((a, b, meet, join))

    expressions = result.expressions
    seen = set()

    def constraint(expr, lo=None, hi=None, kind='other'):
        entries = tuple(sorted(expr.dict().items()))
        if not any(i != -1 and c for i, c in entries):
            return
        signature = entries, lo, hi
        if signature in seen:
            return
        seen.add(signature)
        lp.add_constraint(expr, min=lo, max=hi)
        stats['constraints'] += 1
        stats[kind+'_constraints'] += 1

    # The global flags already satisfy their own nested constraints from the
    # binary pivot bounds. Only new subspaces need these connections.
    for v in sorted(vertices):
        for a, b in combinations(spaces[v].values(), 2):
            if a not in result.integer_variables and b not in result.integer_variables:
                continue
            S, T = result.subspaces[a], result.subspaces[b]
            if T.is_subspace(S):
                a, b, S, T = b, a, T, S
            if S.is_subspace(T):
                constraint(expressions[b]-expressions[a], 0,
                           T.dimension()-S.dimension(), 'nested')
    for a, b, meet, join in lattice:
        constraint(expressions[meet]+expressions[join]-expressions[a]-expressions[b],
                   0, kind='supermodular')
    for source, kernel, image in source_transfers:
        constraint(expressions[image]-expressions[source]+expressions[kernel],
                   0, kind='image')
    for i, pairs in preimages.items():
        v, w, A, kernel, image = arrows[i]
        kernel_id = spaces[v].get(_key(kernel))
        for target_id, preimage_id in pairs.items():
            if kernel_id is not None:
                constraint(expressions[target_id]-expressions[preimage_id]+expressions[kernel_id],
                           0, kind='preimage_lower')
            constraint(expressions[preimage_id]+expressions[top[w]]-
                       expressions[top[v]]-expressions[target_id], 0,
                       kind='preimage_upper')
        for a, b in combinations(pairs, 2):
            S, T = result.subspaces[a], result.subspaces[b]
            if T.is_subspace(S):
                a, b, S, T = b, a, T, S
            if S.is_subspace(T):
                constraint(expressions[b]-expressions[a]-expressions[pairs[b]]+
                           expressions[pairs[a]], 0, kind='interval')
    for v, image_id in joint_images.items():
        if image_id is None:
            continue
        expression = -expressions[image_id]
        ambient_sum = 0
        for i in incoming[v]:
            source = arrows[i][0]
            expression += expressions[top[source]]
            ambient_sum += len(vertices[source])
        constraint(expression, hi=ambient_sum-result.subspaces[image_id].dimension(),
                   kind='joint_image')
    for v, kernel_id in joint_kernels.items():
        if kernel_id is not None:
            expression = expressions[top[v]]-expressions[kernel_id]
            expression -= lp.sum(expressions[top[arrows[i][1]]] for i in outgoing[v])
            constraint(expression, hi=0, kind='joint_kernel')
    stats['vertices'] = len(vertices)
    stats['tracked_spaces'] = len(result.subspaces)
    stats['seconds'] = perf_counter()-started
    result.statistics = dict(stats)
    if parallel_statistics is not None:
        result.statistics['parallel_maps'] = parallel_statistics
    return result

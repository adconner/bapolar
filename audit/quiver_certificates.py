"""Optional exact certificates for a *whole supplied finite quiver*.

These helpers do not participate in the weak-apolarity search.  A certificate
decides only the subrepresentation problem supplied here, with its fixed
dimension vector and closed lower/upper containment conditions.  It does not
classify Schubert cells, enumerate all solutions, certify later coupled
degrees, or establish a full ideal's Hilbert function or saturation.

Arrow matrices act on column vectors.  Sage subspaces are represented by rows,
so their images are computed by multiplying by the transposed arrow matrix.
"""
from dataclasses import dataclass
from itertools import combinations

from sage.all import QQ, ZZ, VectorSpace, gcd, lcm, matrix, vector


@dataclass
class BoundsCertificate:
    status: str
    lower: dict
    upper: dict
    witness: object
    residual_zero: bool
    obstruction: object
    updates: int


@dataclass
class GradingCertificate:
    certified: bool
    weights: dict
    arrow_degrees: tuple
    obstruction: object


def _data(vertex_dimensions, arrows, field=None):
    dimensions = dict(vertex_dimensions)
    for size in dimensions.values():
        if size not in ZZ or size < 0:
            raise ValueError("vertex dimensions must be nonnegative integers")
    dimensions = {v: int(n) for v, n in dimensions.items()}
    arrows = tuple(arrows)
    if field is None:
        field = arrows[0][2].base_ring() if arrows else QQ
    if not field.is_field() or not field.is_exact():
        raise ValueError("certificates require an exact field")
    normalized = []
    for source, target, arrow in arrows:
        if source not in dimensions or target not in dimensions:
            raise ValueError("arrow endpoint is not a vertex")
        if arrow.nrows() != dimensions[target] or arrow.ncols() != dimensions[source]:
            raise ValueError("arrow matrix has the wrong shape")
        normalized.append((source, target, matrix(field, arrow)))
    spaces = {v: VectorSpace(field, n) for v, n in dimensions.items()}
    return dimensions, tuple(normalized), field, spaces


def _bounds(spaces, lower, upper):
    lower, upper = dict(lower or {}), dict(upper or {})
    if (set(lower) | set(upper)) - set(spaces):
        raise ValueError("bound supplied for an unknown vertex")
    lo, hi = {}, {}
    for v, ambient in spaces.items():
        lo[v] = ambient.zero_subspace() if v not in lower else _subspace(ambient, lower[v])
        hi[v] = ambient if v not in upper else _subspace(ambient, upper[v])
    return lo, hi


def _subspace(ambient, value):
    if (value.base_ring() != ambient.base_ring()
            or value.degree() != ambient.dimension()):
        raise ValueError("bound has a different ambient vector space")
    return ambient.subspace(value.basis())


def _image(arrow, space, target):
    return target.subspace((space.basis_matrix() * arrow.transpose()).rows())


def _preimage(arrow, space):
    # Rows of the right kernel are all linear forms vanishing on space.
    return (space.basis_matrix().right_kernel_matrix() * arrow).right_kernel()


def propagate_bounds(vertex_dimensions, arrows, target_dimensions, *,
                     lower=None, upper=None, field=None):
    """Propagate forced images and preimages, returning a sound certificate.

    For every arrow F:s->t, propagate L_t += F(L_s) and
    H_s &= F^{-1}(H_t).  A bound of the requested dimension pins that vertex.
    At the fixed point, if F(H_s) <= L_t for every arrow, all remaining choices
    are independent Grassmannians and ``status == 'feasible'`` includes an
    actual subrepresentation.  ``unknown`` makes no feasibility claim.

    All operations are exact.  Every strict update increases a lower dimension
    or decreases an upper dimension, so there are at most twice the sum of the
    ambient dimensions strict updates before a contradiction or termination.
    """
    dimensions, arrows, field, spaces = _data(vertex_dimensions, arrows, field)
    requested = dict(target_dimensions)
    if set(requested) != set(dimensions):
        raise ValueError("target dimensions must specify every vertex")
    if any(d not in ZZ or d < 0 or d > dimensions[v] for v, d in requested.items()):
        raise ValueError("target dimension is outside its ambient space")
    requested = {v: int(d) for v, d in requested.items()}
    lo, hi = _bounds(spaces, lower, upper)
    updates = 0

    def contradiction():
        for v in spaces:
            if not lo[v].is_subspace(hi[v]):
                return (v, "forced lower space is outside the upper space")
            if lo[v].dimension() > requested[v]:
                return (v, "forced lower dimension exceeds the target")
            if hi[v].dimension() < requested[v]:
                return (v, "allowed upper dimension is below the target")
        return None

    while True:
        obstruction = contradiction()
        if obstruction is not None:
            return BoundsCertificate("infeasible", lo, hi, None, False, obstruction, updates)
        changed = False
        for v in spaces:
            if lo[v].dimension() == requested[v] and hi[v] != lo[v]:
                hi[v] = lo[v]
                changed = True
                updates += 1
            if hi[v].dimension() == requested[v] and lo[v] != hi[v]:
                lo[v] = hi[v]
                changed = True
                updates += 1
        for source, target, arrow in arrows:
            image = _image(arrow, lo[source], spaces[target])
            new_lower = lo[target] + image
            if new_lower != lo[target]:
                lo[target] = new_lower
                changed = True
                updates += 1
            new_upper = hi[source].intersection(_preimage(arrow, hi[target]))
            if new_upper != hi[source]:
                hi[source] = new_upper
                changed = True
                updates += 1
        if not changed:
            break

    residual_zero = all(_image(arrow, hi[source], spaces[target]).is_subspace(lo[target])
                        for source, target, arrow in arrows)
    if not residual_zero:
        return BoundsCertificate("unknown", lo, hi, None, False, None, updates)
    witness = {}
    for v in spaces:
        selected = lo[v]
        for row in hi[v].basis():
            if selected.dimension() == requested[v]:
                break
            if row not in selected:
                selected = selected + spaces[v].span([row])
        witness[v] = selected
    return BoundsCertificate("feasible", lo, hi, witness, True, None, updates)


def diagonal_grading(vertex_dimensions, arrows, *, lower=None, upper=None):
    """Find an integer arrow-rescaling grading with simple vertex weights.

    This rational certificate solves lambda[t,j]-lambda[s,i]=delta[a] for
    each nonzero arrow entry, and asks that all weights at each vertex differ.
    Optional lower/upper subspaces must be torus-invariant too.  This is a
    sufficient condition, not a necessary test for combinatorial decidability.
    Failure to find a certificate never proves nonexistence of subrepresentations.

    A certificate gives a diagonal G_m action preserving the entire closed
    problem.  Every nonempty projective invariant subrepresentation variety
    has a fixed point, so existence is equivalent to a coordinate solution.
    Frozen bounds and *all* later coupling maps must be included in that same
    invariant problem; this claim does not apply to an individual open chart.
    """
    dimensions, arrows, field, spaces = _data(vertex_dimensions, arrows)
    if field != QQ:
        raise ValueError("the grading detector currently requires rational matrices")
    lo, hi = _bounds(spaces, lower, upper)
    offsets = {}
    count = 0
    for v, n in dimensions.items():
        offsets[v] = count
        count += n
    unknowns = count + len(arrows)
    equations = []
    for a, (source, target, arrow) in enumerate(arrows):
        for (j, i), coefficient in arrow.dict().items():
            if coefficient:
                row = vector(QQ, unknowns)
                row[offsets[target]+j] += 1
                row[offsets[source]+i] -= 1
                row[count+a] -= 1
                equations.append(row)
    # Infinitesimal preservation is equivalent to torus preservation for an
    # integer diagonal operator over QQ; all its eigenspaces are defined over QQ.
    for v in dimensions:
        for space in (lo[v], hi[v]):
            basis = space.basis_matrix()
            annihilator = basis.right_kernel_matrix()
            for left in annihilator.rows():
                for right in basis.rows():
                    row = vector(QQ, unknowns)
                    for i in range(dimensions[v]):
                        row[offsets[v]+i] = left[i]*right[i]
                    if row:
                        equations.append(row)
    kernel = matrix(QQ, len(equations), unknowns, equations).right_kernel().basis()
    pairs = [(offsets[v]+i, offsets[v]+j)
             for v, n in dimensions.items() for i, j in combinations(range(n), 2)]
    for i, j in pairs:
        if all(row[i] == row[j] for row in kernel):
            return GradingCertificate(False, {}, (),
                                      (i, j, "these vertex weights must coincide"))
    # A nonzero difference on this moment curve has at most len(kernel)-1
    # roots.  This finite bound therefore guarantees finding a rational point
    # off the union of the within-vertex equality hyperplanes.
    solution = vector(QQ, unknowns)
    for parameter in range(len(pairs)*max(0, len(kernel)-1)+1):
        candidate = sum((parameter**i * row for i, row in enumerate(kernel)),
                        vector(QQ, unknowns))
        if all(candidate[i] != candidate[j] for i, j in pairs):
            solution = candidate
            break
    else:
        raise AssertionError("the finite hyperplane avoidance bound failed")
    solution *= lcm(c.denominator() for c in solution)
    common = gcd([ZZ(c) for c in solution])
    if common:
        solution /= common
    weights = {v: tuple(ZZ(solution[offsets[v]+i]) for i in range(n))
               for v, n in dimensions.items()}
    degrees = tuple(ZZ(solution[count+a]) for a in range(len(arrows)))
    certificate = GradingCertificate(True, weights, degrees, None)
    if not verify_diagonal_grading(dimensions, arrows, certificate, lower=lo, upper=hi):
        raise AssertionError("constructed grading failed independent verification")
    return certificate


def verify_diagonal_grading(vertex_dimensions, arrows, certificate, *, lower=None, upper=None):
    """Verify a grading directly, without trusting the nullspace calculation."""
    dimensions, arrows, field, spaces = _data(vertex_dimensions, arrows)
    if field != QQ:
        raise ValueError("the grading verifier currently requires rational matrices")
    lo, hi = _bounds(spaces, lower, upper)
    if (not certificate.certified or set(certificate.weights) != set(dimensions)
            or len(certificate.arrow_degrees) != len(arrows)):
        return False
    for v, n in dimensions.items():
        weights = certificate.weights[v]
        if len(weights) != n or len(set(weights)) != n or any(w not in ZZ for w in weights):
            return False
        for space in (lo[v], hi[v]):
            # Project to every weight space.  Distinct weights make these the
            # coordinate lines, in any characteristic, without a Lie shortcut.
            for row in space.basis():
                for i, coefficient in enumerate(row):
                    if coefficient and spaces[v].gen(i) not in space:
                        return False
    for a, (source, target, arrow) in enumerate(arrows):
        degree = certificate.arrow_degrees[a]
        if degree not in ZZ:
            return False
        for (j, i), coefficient in arrow.dict().items():
            if coefficient and certificate.weights[target][j]-certificate.weights[source][i] != degree:
                return False
    return True

"""Standard bases restricted to a downward closed set of physical degrees.

The final variables are parameters, of degree zero.  They remain polynomial
variables: neither their degree nor their possible specializations are cut off.
"""
from functools import cache
from pathlib import Path

import sage.all
from sage.libs.singular.standard_options import LibSingularGBDefaultContext


@cache
def _native():
    from sage.misc.cython import cython_import
    return cython_import(str(Path(__file__).with_name('_multigraded_gb.pyx')),
                         use_cache=True, annotate=False, sage_namespace=False)


@cache
def _maximal_degrees(degrees):
    return tuple(d for d in sorted(set(degrees))
                 if not any(d != e and all(a <= b for a, b in zip(d, e))
                            for e in degrees))


def multigraded_groebner_basis(ideal, dims, degrees, *, preserve_outside=True,
                              statistics=None):
    """Compute a basis valid in all degrees below one of ``degrees``.

    ``dims`` gives the consecutive blocks of tensor variables. Remaining
    variables are parameters. Input generators must be homogeneous for these
    block degrees; parameter degree is unrestricted.

    Irrelevant S-pairs are removed inside Singular, before reduction. Original
    generators outside the requested downset are retained by default, so the
    returned generators define exactly the input ideal. They are a standard
    basis only in the requested downset, not a global standard basis.

    The optional dictionary ``statistics`` receives native callback/pair counts.
    """
    dims = tuple(map(int, dims))
    degrees = tuple(tuple(map(int, d)) for d in degrees)
    if not dims or any(d <= 0 for d in dims) or sum(dims) > ideal.ring().ngens():
        raise ValueError('dims must describe positive blocks of ring variables')
    if not degrees or any(len(d) != len(dims) or min(d) < 0 for d in degrees):
        raise ValueError('at least one nonnegative multidegree is required')
    degrees = _maximal_degrees(degrees)
    offsets = [0]
    groups = []
    for i, size in enumerate(dims):
        offsets.append(offsets[-1]+size)
        groups.extend([i]*size)
    groups.extend([-1]*(ideal.ring().ngens()-offsets[-1]))

    inside, outside = [], []
    for p in ideal.gens():
        if not p:
            continue
        degree = None
        for e in p.exponents():
            current = tuple(sum(e[a:b]) for a, b in zip(offsets, offsets[1:]))
            if degree is not None and current != degree:
                raise ValueError('multidegree truncation requires homogeneous generators')
            degree = current
        if any(all(a <= b for a, b in zip(degree, d)) for d in degrees):
            inside.append(p)
        elif preserve_outside:
            outside.append(p)

    if not inside:
        if statistics is not None:
            statistics.update(callbacks=0, skipped_pairs=0)
        return tuple(outside) or (ideal.ring().zero(),)
    # Reset incremental/degree-bound options as well as requesting reduction;
    # the callback's queue invariant requires the ordinary initialization path.
    with LibSingularGBDefaultContext():
        result, callbacks, skipped, bad = _native().truncated_std(
            ideal.ring().ideal(inside), groups, degrees)
    if bad:
        raise RuntimeError('Singular inserted a polynomial outside the requested multidegrees')
    if statistics is not None:
        statistics.update(callbacks=callbacks, skipped_pairs=skipped)
    return tuple(result)+tuple(outside)

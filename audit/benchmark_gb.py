"""Compare unrestricted std with native multidegree pruning on dense bilinears.

Run with sage -python audit/benchmark_gb.py. Compilation is warmed up before
timing; both paths recompute every basis, without Sage's ideal method cache.
"""
import argparse
import hashlib
import json
from pathlib import Path
import random
from statistics import median
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import QQ, GF, PolynomialRing, prod
from sage.libs.singular.standard_options import LibSingularGBDefaultContext
from sage.rings.polynomial.multi_polynomial_ideal_libsingular import std_libsingular
from sage.version import version as sage_version
from multigraded_gb import multigraded_groebner_basis


def run(size, repeats, field):
    R = PolynomialRing(field, ['a%d' % i for i in range(size)]+
                             ['b%d' % i for i in range(size)])
    xs, ys = R.gens()[:size], R.gens()[size:]
    rng = random.Random(562)
    forms = [sum(field(rng.randrange(1, 101))*x*y for x in xs for y in ys)
             for _ in range(2*size-1)]
    I = R.ideal(forms)
    # Warm up the Cython import and both code paths before measuring.
    multigraded_groebner_basis(I, (size, size), ((1, 1),))
    with LibSingularGBDefaultContext():
        std_libsingular(I)
    cases = []
    for degrees in (((1, 1),), ((2, 1), (1, 2))):
        times = {'full': [], 'truncated': []}
        for _ in range(repeats):
            with LibSingularGBDefaultContext():
                start = perf_counter()
                full = tuple(std_libsingular(I))
                times['full'].append(perf_counter()-start)
            stats = {}
            start = perf_counter()
            basis = multigraded_groebner_basis(I, (size, size), degrees, statistics=stats)
            times['truncated'].append(perf_counter()-start)
        # Check the actual returned list, without recomputing its full basis.
        checked = 0
        for degree in degrees:
            from sage.combinat.integer_vector import IntegerVectors
            for e in IntegerVectors(degree[0], size):
                for f in IntegerVectors(degree[1], size):
                    m = prod(x**k for x, k in zip(R.gens(), tuple(e)+tuple(f)))
                    assert m.reduce(basis) == m.reduce(full)
                    checked += 1
        cases.append({'degrees': degrees, 'full_generators': len(full),
                      'truncated_generators': len(basis), **stats,
                      'normal_forms_checked': checked,
                      'median_seconds': {k: median(v) for k, v in times.items()},
                      'speedup': median(times['full'])/median(times['truncated'])})
    return {'field': str(field), 'block_dimensions': [size, size],
            'input_generators': len(forms), 'cases': cases}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--size', type=int, default=4)
    parser.add_argument('--repeats', type=int, default=7)
    args = parser.parse_args()
    if args.size < 2 or args.repeats < 1:
        parser.error('size must be at least two and repeats positive')
    root = Path(__file__).resolve().parents[1]
    result = {'sage': sage_version, 'repeats': args.repeats,
              'source_sha256': {name: hashlib.sha256((root/name).read_bytes()).hexdigest()
                                for name in ('multigraded_gb.py', '_multigraded_gb.pyx')},
              'benchmarks': [run(args.size, args.repeats, F) for F in (QQ, GF(32003))]}
    path = root/'audit'/'truncation-results.json'
    path.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))

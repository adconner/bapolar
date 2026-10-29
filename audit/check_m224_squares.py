"""Independent quartic-square exclusion of the saved M224 degree-3 ideal.

Literal polynomial products and exact linear algebra only: no Groebner basis
or square-constraint implementation is used. An independent first-jet matrix
certifies the required generic lower bound at explicit integral points.
"""
from collections import defaultdict
import hashlib
from itertools import combinations_with_replacement
import json
from pathlib import Path
from random import Random
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import GF, QQ, matrix, prod
from audit.check_m224_degree3 import ARTIFACT, Component, ROOT, code


def verify_square(all_quartics=False):
    start = perf_counter()
    problem = code.BorderApolarity(code.matrixmult_ti(2, 2, 4))
    saved = json.loads(ARTIFACT.read_text())
    generators = [problem.R0(p) for p in saved['generators']]
    if any(sum(problem.polynomial_tm(p)) < 2 for p in generators):
        raise AssertionError('the degree-four argument requires generators of degree at least two')
    quadratic = [p for p in generators if sum(problem.polynomial_tm(p)) == 2]
    degree = (1, 1, 2)
    field = GF(32003)
    # Distinct integral affine points, separate from the production Random(0)
    # point set. Every block's first homogeneous coordinate is set to one.
    coordinates = [i for block, d in enumerate(problem.dims)
                   for i in range(problem.vixs[block]+1, problem.vixs[block+1])]
    seed = 22412
    random = Random(seed)
    points = [[random.randrange(1, 1001) for _ in coordinates] for _ in range(12)]
    requested = [(a, b, 4-a-b) for a in range(5) for b in range(5-a)] if all_quartics else [degree]
    products_by_degree = defaultdict(list)
    for p, q in combinations_with_replacement(quadratic, 2):
        product_degree = tuple(a+b for a, b in zip(problem.polynomial_tm(p), problem.polynomial_tm(q)))
        if product_degree in requested:
            products_by_degree[product_degree].append(p*q)
    records = []
    for current_degree in requested:
        component = Component(problem, current_degree)
        entries, nrows = {}, 0
        for p in products_by_degree[current_degree]:
            for exponent, coefficient in p.dict().items():
                entries[nrows, component.index[tuple(exponent)]] = coefficient
            nrows += 1
        products = matrix(QQ, nrows, component.size, entries)
        rank_modp = int(products.change_ring(field).rank())
        rank_QQ = int(products.rank())
        quotient = component.size-rank_QQ
        exponents = [tuple(m.exponents()[0][i] for i in coordinates) for m in component.monomials]
        rows = []
        for point in points:
            point = list(map(field, point))
            values = [prod(x**e for x, e in zip(point, exponent)) for exponent in exponents]
            rows.append(values)
            for j in range(len(point)):
                rows.append([exponent[j]*value/point[j] for exponent, value in zip(exponents, values)])
        jets = matrix(field, rows)
        jet_rank = int(jets.rank())
        records.append(dict(degree=current_degree, product_matrix_shape=products.dimensions(),
            product_rank_QQ=rank_QQ, product_rank_modp=rank_modp,
            square_quotient_dimension_QQ=quotient, jet_matrix_shape=jets.dimensions(),
            certified_jet_rank=jet_rank, fails=quotient < jet_rank))
    focused = next(record for record in records if record['degree'] == degree)
    if tuple(focused[key] for key in ('product_matrix_shape', 'product_rank_QQ', 'product_rank_modp',
                                     'square_quotient_dimension_QQ', 'certified_jet_rank')) != (
                                         (1520, 1152), 943, 943, 209, 216):
        raise AssertionError('the saved ideal or independent square ranks changed')
    return dict(focused, tensor='M224', rank_target=12,
        quadratic_generators=len(quadratic), prime=int(field.order()),
        independent_jet_seed=seed, independent_integral_affine_points=points,
        excluded_from_generic_rank12_point_component=focused['fails'], quartics=records,
        source_sha256={name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                       for name in ('audit/check_m224_squares.py', 'audit/M224-degree3-results.json')},
        seconds=perf_counter()-start)


if __name__ == '__main__':
    result = verify_square(all_quartics=True)
    (ROOT/'audit'/'M224-square-results.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({key: value for key, value in result.items()
                      if key not in ('source_sha256', 'independent_integral_affine_points')}), flush=True)

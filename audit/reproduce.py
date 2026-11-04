"""Reproduce the finite border-apolarity obstructions in CHL (2023).

Search over QQ with exact Z3 feasibility; independently check candidate spaces
and multiplication maps. The final (111) exclusions use exact finite-field
linear algebra, which certifies lower bounds on their characteristic-zero ranks.
"""
import argparse
from collections import Counter
import contextlib
import hashlib
from itertools import product, combinations_with_replacement
import json
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import *
from itertools import product, combinations_with_replacement
from sage.version import version as sage_version
from audit.support import ROOT, load_code, determinant_tensor
from audit.exact import ExactBinaryProgram


def component_basis(problem, candidate):
    J = candidate
    if problem.num_params(J):
        raise RuntimeError('candidate has parameters; it needs a family rank test')
    a, b, c = problem.dims
    rows = []
    for p in J.gens():
        if p and problem.polynomial_tm(p) == (1, 1, 0):
            row = [QQ.zero()] * (a*b)
            for exponent, coefficient in p.dict().items():
                indices = [i for i, k in exponent.sparse_iter() for _ in range(k)]
                i, j = indices
                row[i*b+j-a] += coefficient
            rows.append(row)
    return matrix(QQ, rows).row_space().basis_matrix()


def multiplication_map(S, a, b, side):
    n = (a, b)[side]
    pairs = list(combinations_with_replacement(range(n), 2))
    pair_index = {pair: i for i, pair in enumerate(pairs)}
    entries = {}
    for row, vector in enumerate(S):
        for ij, coefficient in vector.dict().items():
            i, j = divmod(ij, b)
            for k in range(n):
                index = (pair_index[tuple(sorted((i, k)))] * b+j if side == 0 else
                         i*len(pairs)+pair_index[tuple(sorted((j, k)))])
                entries[(index, row*n+k)] = coefficient
    return matrix(QQ, len(pairs)*(b if side == 0 else a), S.nrows()*n, entries)


def verify_candidate(problem, S, r):
    a, b, c = problem.dims
    if S.nrows() != a*b-r:
        raise AssertionError('wrong (110) codimension')
    slices = code.flatten_to_matrix_subspace((problem.T, problem.dims), [0], [1])
    contraction = matrix(QQ, [m.list() for m in slices])
    if not (S*contraction.T).is_zero():
        raise AssertionError('candidate is not apolar')
    E = S.right_kernel_matrix()
    for x in problem.Bxs:
        action = (x[:a, :a].tensor_product(identity_matrix(QQ, b)) +
                  identity_matrix(QQ, a).tensor_product(x[a:a+b, a:a+b]))
        if not (E*action*S.T).is_zero():
            raise AssertionError('candidate is not Borel fixed')
    ranks = [multiplication_map(S, a, b, side).rank() for side in (0, 1)]
    limits = [binomial(a+1, 2)*b-r, a*binomial(b+1, 2)-r]
    if any(rank > limit for rank, limit in zip(ranks, limits)):
        raise AssertionError('candidate fails a multiplication test')
    return list(map(int, ranks))


def verify_111(bases, n, r):
    field = GF(32003)
    complements = [S.right_kernel_matrix().change_ring(field).tensor_product(identity_matrix(field, n))
                   for S in bases]
    order1 = [j*n*n+k*n+i for i, j, k in product(range(n), repeat=3)]
    order2 = [k*n*n+i*n+j for i, j, k in product(range(n), repeat=3)]
    ab = [M.row_space() for M in complements]
    bc = [M[:, order1].row_space() for M in complements]
    ca = [M[:, order2].row_space() for M in complements]
    dimensions = Counter()
    for i, V in enumerate(ab):
        for j, W in enumerate(bc):
            pair = V.intersection(W)
            for k, U in enumerate(ca):
                dimension = pair.intersection(U).dimension()
                dimensions[int(dimension)] += 1
                if dimension >= r:
                    raise AssertionError('a triple survives the modular (111) check')
    return {'prime': 32003, 'triples_checked': sum(dimensions.values()),
            'quotient_dimension_upper_bounds': dict(sorted(dimensions.items())),
            'minimum_certified_rank': n**3-max(dimensions)}


def run_case(name, relation_size_bound):
    dims, r, expected = {'M222': ((2, 2, 2), 6, 0),
                         'M223': ((2, 2, 3), 9, 0),
                         'M233': ((3, 2, 3), 13, 0),
                         'M333': ((3, 3, 3), 16, 8),
                         'det3': (None, 16, 4)}[name]
    start = time.monotonic()
    before = ExactBinaryProgram.checks, ExactBinaryProgram.unsat_checks
    log_path = ROOT / 'audit' / (name + '.log')
    with log_path.open('w') as log, contextlib.redirect_stdout(log):
        problem = code.BorderApolarity(code.matrixmult_ti(*dims) if dims else determinant_tensor(code),
                                       backend='z3')
        candidates = list(problem.get_ideals_for_tm(
            r, ((1, 1, 0),), ((2, 1, 0), (1, 2, 0)),
            lp_interval_length_bound=relation_size_bound))
        if len(candidates) != expected:
            raise AssertionError('%s: expected %d candidates, got %d' % (name, expected, len(candidates)))
        bases = [component_basis(problem, candidate) for candidate in candidates]
        ranks = [verify_candidate(problem, S, r) for S in bases]
        triple_result = verify_111(bases, problem.dims[0], r) if bases else None
    result = {'rank_tested': r, '110_candidates': len(candidates),
              '210_120_ranks_over_QQ': ranks, '111': triple_result,
              'exact_feasibility_checks': ExactBinaryProgram.checks-before[0],
              'exact_infeasibility_checks': ExactBinaryProgram.unsat_checks-before[1],
              'seconds': float(time.monotonic()-start).__round__(3)}
    artifact = [[[ [int(ij // problem.dims[1]),
                    int(ij % problem.dims[1]), str(value)]
                   for ij, value in row.dict().items()] for row in S] for S in bases]
    (ROOT / 'audit' / (name + '-candidates.json')).write_text(json.dumps(artifact, indent=2) + '\n')
    print(name + ': ' + json.dumps(result), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', action='append', choices=['M222', 'M223', 'M233', 'M333', 'det3'])
    parser.add_argument('--relation-size-bound', type=int, default=1,
                        help='pruning strength; reducing it preserves completeness (default: 1)')
    args = parser.parse_args()
    code, _ = load_code()
    results_path = ROOT / 'audit' / 'results.json'
    results = json.loads(results_path.read_text()) if results_path.exists() else {}
    results.update({'paper': 'https://doi.org/10.1017/fmp.2023.14',
                    'sage': sage_version, 'feasibility_solver': 'Z3 exact integer pseudo-Boolean',
                    'relation_size_bound': args.relation_size_bound,
                    'source_sha256': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                                      for name in ('bapolar.py', 'misc.py', 'tensors.py', 'quiver_ip.py',
                                                   'multigraded_gb.py', '_multigraded_gb.pyx',
                                                   'lazy_flag_cuts.py', 'lazy_combinatorics.py',
                                                   'scip_lazy.py', 'subspace_cuts.py',
                                                   'quiver_maps.py', 'audit/exact.py', 'z3_backend.py')}})
    for name in args.case or ['M222', 'M223', 'M233', 'M333', 'det3']:
        case_result = run_case(name, args.relation_size_bound)
        if results_path.exists():
            results.setdefault('cases', {}).update(json.loads(results_path.read_text()).get('cases', {}))
        results.setdefault('cases', {})[name] = case_result
        results_path.write_text(json.dumps(results, indent=2, sort_keys=True) + '\n')

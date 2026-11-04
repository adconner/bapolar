"""Ordinary exact weak-border-apolarity checks for M_{224}.

Run with ``sage -python audit/check_m224.py``.  This checks all three pairs in
one fixed tensor coordinate system, without square/subspace/derived-map cuts.
Z3 supplies exact Boolean feasibility; QQ and GF(32003) independently check
the returned finite subspaces. Parameter families are recorded, never silently
replaced by a generic or sampled point.
"""
import contextlib
from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import QQ, GF, binomial, identity_matrix, matrix
from sage.version import version as sage_version
from audit.support import ROOT, load_code
from audit.exact import ExactBinaryProgram
from audit.reproduce import multiplication_map

code, namespace = load_code()


def component_basis(problem, candidate, pair):
    J = candidate
    if problem.num_params(J):
        raise ValueError('a parameter family requires a family rank test')
    first, second = pair
    a, b = problem.dims[first], problem.dims[second]
    degree = tuple(int(i in pair) for i in range(3))
    offsets = [0, int(problem.dims[0]), int(problem.dims[0]+problem.dims[1])]
    rows = []
    for p in J.gens():
        if not p or problem.polynomial_tm(p) != degree:
            continue
        row = [QQ.zero()]*(a*b)
        for exponent, coefficient in p.dict().items():
            indices = [i for i, k in exponent.sparse_iter() for _ in range(k)]
            i, j = (indices[0]-offsets[first], indices[1]-offsets[second])
            row[i*b+j] += coefficient
        rows.append(row)
    return matrix(QQ, len(rows), a*b, rows).row_space().basis_matrix()


def verify_candidate(problem, S, r, pair):
    first, second = pair
    a, b = problem.dims[first], problem.dims[second]
    if S.nrows() != a*b-r:
        raise AssertionError('wrong pair codimension')
    slices = code.flatten_to_matrix_subspace((problem.T, problem.dims), [first], [second])
    contraction = matrix(QQ, [m.list() for m in slices])
    if not (S*contraction.T).is_zero():
        raise AssertionError('candidate is not apolar')
    E = S.right_kernel_matrix()
    offsets = [0, int(problem.dims[0]), int(problem.dims[0]+problem.dims[1])]
    for x in problem.Bxs:
        f, s = offsets[first], offsets[second]
        action = (x[f:f+a, f:f+a].tensor_product(identity_matrix(QQ, b))+
                  identity_matrix(QQ, a).tensor_product(x[s:s+b, s:s+b]))
        if not (E*action*S.T).is_zero():
            raise AssertionError('candidate is not Borel fixed')
    ranks = [multiplication_map(S, a, b, side).rank() for side in (0, 1)]
    bounds = [binomial(a+1, 2)*b-r, a*binomial(b+1, 2)-r]
    if any(rank > bound for rank, bound in zip(ranks, bounds)):
        raise AssertionError('candidate fails a multiplication test')
    return list(map(int, ranks))


def search_pair(problem, pair, r):
    degree = tuple(int(i in pair) for i in range(3))
    checked = tuple(tuple(n+int(i == side) for i, n in enumerate(degree)) for side in pair)
    before = ExactBinaryProgram.checks, ExactBinaryProgram.unsat_checks
    start = perf_counter()
    label = ''.join(map(str, degree))+'-r'+str(r)
    with (ROOT/'audit'/('M224-'+label+'.log')).open('w') as log, contextlib.redirect_stdout(log):
        candidates = list(problem.get_ideals_for_tm(
            r, (degree,), checked, backend='z3', subspace_budget=0))
    bases, point_indices, ranks, families = [], [], [], []
    for index, candidate in enumerate(candidates):
        J = candidate
        parameters = int(problem.num_params(J))
        families.append({'index': index, 'parameters': parameters,
                         'ring_variables': list(map(str, J.ring().gens())),
                         'generators': list(map(str, J.gens()))})
        if parameters:
            continue
        S = component_basis(problem, candidate, pair)
        ranks.append(verify_candidate(problem, S, r, pair))
        bases.append(S)
        point_indices.append(index)
    result = {'degree': degree, 'rank_tested': r, 'candidates': len(candidates),
              'parameter_histogram': dict(Counter(int(problem.num_params(c)) for c in candidates)),
              'point_candidate_indices': point_indices, 'point_multiplication_ranks_QQ': ranks,
              'exact_feasibility_checks': ExactBinaryProgram.checks-before[0],
              'exact_infeasibility_checks': ExactBinaryProgram.unsat_checks-before[1],
              'seconds': perf_counter()-start, 'families': families}
    print(json.dumps({k: v for k, v in result.items() if k not in
                      ('families', 'point_candidate_indices', 'point_multiplication_ranks_QQ')}), flush=True)
    return result, bases


def embed_complement(S, pair, dims, field=QQ):
    a, b, c = map(int, dims)
    missing = next(i for i in range(3) if i not in pair)
    E = S.right_kernel_matrix().change_ring(field)
    M = E.tensor_product(identity_matrix(field, dims[missing]))
    order = []
    for coordinates in product(range(a), range(b), range(c)):
        pair_index = coordinates[pair[0]]*dims[pair[1]]+coordinates[pair[1]]
        order.append(pair_index*dims[missing]+coordinates[missing])
    return M[:, order].row_space()


def direct_111_map(bases, dims, field=QQ):
    """Rows are literal products of bilinear generators and missing variables."""
    dims = tuple(map(int, dims))
    columns = dims[0]*dims[1]*dims[2]
    entries, nrows = {}, 0
    for pair, S in zip(((0, 1), (0, 2), (1, 2)), bases):
        missing = next(i for i in range(3) if i not in pair)
        for row in S:
            for k in range(dims[missing]):
                for ij, coefficient in row.dict().items():
                    i, j = divmod(ij, dims[pair[1]])
                    coordinates = [None]*3
                    coordinates[pair[0]], coordinates[pair[1]], coordinates[missing] = i, j, k
                    column = ((coordinates[0]*dims[1]+coordinates[1])*dims[2]+coordinates[2])
                    entries[nrows, column] = field(coefficient)
                nrows += 1
    return matrix(field, nrows, columns, entries)


def check_111(problem, ab, ac, bc, r):
    field = GF(32003)
    ab_spaces = [embed_complement(S, (0, 1), problem.dims) for S in ab]
    ac_spaces = [embed_complement(S, (0, 2), problem.dims) for S in ac]
    bc_spaces = [embed_complement(S, (1, 2), problem.dims) for S in bc]
    pair_dimensions, pairs = [], []
    for i, V in enumerate(ab_spaces):
        for j, W in enumerate(ac_spaces):
            P = V.intersection(W)
            pairs.append((i, j, P))
            pair_dimensions.append({'ab_index': i, 'ac_index': j,
                                    'dimension_QQ': int(P.dimension())})
    print('AB/AC pair intersection dimensions:', [p['dimension_QQ'] for p in pair_dimensions], flush=True)
    counts, survivors, checked = Counter(), [], 0
    modular_bc = [W.basis_matrix().change_ring(field).row_space() for W in bc_spaces]
    for W, modular in zip(bc_spaces, modular_bc):
        if W.dimension() != modular.dimension():
            raise AssertionError('bad prime lowers a BC complement dimension')
    for i, j, P in pairs:
        modular = P.basis_matrix().change_ring(field).row_space()
        if modular.dimension() != P.dimension():
            raise AssertionError('bad prime lowers an AB/AC intersection dimension')
        for k, W in enumerate(modular_bc):
            checked += 1
            dimension = int(modular.intersection(W).dimension())
            counts[dimension] += 1
            if dimension >= r:
                exact_dimension = int(P.intersection(bc_spaces[k]).dimension())
                if exact_dimension >= r:
                    survivors.append({'ab_index': i, 'ac_index': j, 'bc_point_index': k,
                                      'quotient_dimension_QQ': exact_dimension})
    result = {'prime': int(field.order()), 'AB_AC_intersection_dimensions_QQ': pair_dimensions,
            'all_AB_AC_pairs_excluded_before_BC': all(P.dimension() < r for _, _, P in pairs),
            'point_triples_checked': checked,
            'point_quotient_dimension_upper_bounds_modp': dict(sorted(counts.items())),
            'point_triples_surviving_over_QQ': survivors,
            'parameter_families_not_tested_in_111': True}
    if survivors:
        witness = survivors[0]
        M = direct_111_map([ab[witness['ab_index']], ac[witness['ac_index']],
                            bc[witness['bc_point_index']]], problem.dims)
        rank_QQ, rank_modp = int(M.rank()), int(M.change_ring(field).rank())
        if M.ncols()-rank_QQ != witness['quotient_dimension_QQ']:
            raise AssertionError('direct ideal-product rank disagrees with complement intersection')
        result['direct_111_witness'] = dict(witness, matrix_shape=M.dimensions(),
                                           rank_QQ=rank_QQ, rank_modp=rank_modp)
    return result


if __name__ == '__main__':
    start = perf_counter()
    problem = code.BorderApolarity(code.matrixmult_ti(2, 2, 4))
    result = {'tensor': 'M224', 'tensor_factor_dimensions': list(map(int, problem.dims)),
              'sage': sage_version, 'feasibility_solver': 'Z3 exact integer pseudo-Boolean',
              'ordinary_tests_only': True, 'subspace_budget': 0,
              'paper': 'https://doi.org/10.1017/fmp.2023.14',
              'paper_border_rank_upper_bound': 13,
              'source_sha256': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                                for name in ('bapolar.py', 'misc.py', 'tensors.py', 'quiver_ip.py',
                                             'multigraded_gb.py', '_multigraded_gb.pyx',
                                             'audit/exact.py', 'audit/check_m224.py')}, 'pairs': {}}
    path = ROOT/'audit'/'M224-results.json'
    ab11, _ = search_pair(problem, (0, 1), 11)
    result['rank11_AB'] = ab11
    bases = {}
    for label, pair in [('AB', (0, 1)), ('AC', (0, 2)), ('BC', (1, 2))]:
        record, bases[label] = search_pair(problem, pair, 12)
        result['pairs'][label] = record
        path.write_text(json.dumps(result, indent=2)+'\n')
    result['111'] = check_111(problem, bases['AB'], bases['AC'], bases['BC'], 12)
    result['seconds'] = perf_counter()-start
    path.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({key: value for key, value in result['111'].items()
                      if key != 'point_triples_surviving_over_QQ'}), flush=True)

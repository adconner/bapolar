"""Check CHL's finite outer-structure problems and asymptotic arithmetic.

These checks assume the local contribution bounds (Lemmas 7.2/7.4) and the
global estimate (Lemma 7.7). They are independent of ideal enumeration.
"""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import time

import z3

PUBLISHED_2NN = [22, 32, 44, 58, 75, 93, 114, 136, 161, 187, 215,
                 246, 278, 312, 348, 387, 427, 470, 514, 561, 609]


def outer_structure_feasibility(n, rank, timeout_ms=60000):
    rho = rank-n*n
    solver = z3.Solver()
    solver.set(timeout=timeout_ms)
    # y[s,t,j] means the diagram entry at (s,t) is at least j. Such an
    # entry forces a full s-by-t rectangle of entries at least j.
    ys = {(s, t, j): z3.Bool('y_%d_%d_%d' % (s, t, j))
          for s in range(1, min(n, rho)+1)
          for t in range(1, min(n, rho)+1)
          for j in range(1, 4) if s*t*j <= rho}
    for (s, t, j), variable in ys.items():
        for predecessor in ((s-1, t, j), (s, t-1, j), (s, t, j-1)):
            if all(predecessor):
                solver.add(z3.Implies(variable, ys[predecessor]))
    solver.add(z3.PbEq([(y, 1) for y in ys.values()], rho))
    a, b = [0, 2, 3, 4], [0, 0, n, 2*n]
    for coordinate in (0, 1):
        terms = [(y, (a[j]-a[j-1])*(s, t)[coordinate]+b[j]-b[j-1])
                 for (s, t, j), y in ys.items()]
        solver.add(z3.PbGe(terms, rank))
    start = time.monotonic()
    outcome = solver.check()
    return {'n': n, 'rank_tested': rank, 'rho': rho, 'status': str(outcome),
            'seconds': round(time.monotonic()-start, 3), 'variables': len(ys)}


def asymptotic_arithmetic():
    from sage.all import AA, QQ
    results = {}
    # Substitute rho = (33/25)n. The gap is alpha*n^2 + beta*n;
    # alpha>0 and 25*alpha+beta>0 prove positivity for every n>=25.
    c = Fraction(33, 25)
    checks = []
    for j, a, b_coefficient in ((1, 2, 0), (2, 3, 1), (3, 4, 2)):
        alpha = 1-Fraction(a, 8*j*j)*c*c-Fraction(b_coefficient, j)*c
        beta = c*(1-Fraction(a, j))
        assert alpha > 0 and 25*alpha+beta > 0
        checks.append({'j': j, 'alpha': str(alpha), 'beta': str(beta)})
    results['2nn_abstract_bound_n2_plus_1.32n_for_n_ge_25'] = checks
    # rho = sqrt(8/3)*n. The j=1 endpoint is equality; each j>=2
    # has positive gap for n>=18. Concavity gives strict gaps below it.
    c = AA(QQ(8)/3).sqrt()
    checks = []
    rows = [(3, 0, -2), (6, 0, 0), (8, 1, 0), (11, 1, 0),
            (14, 1, 0), (17, 1, 0), (21, 2, -6), (21, 3, -6)]
    for j, (a, slope, intercept) in enumerate(rows, 1):
        alpha = 1-AA(QQ(a)/(8*j*j))*c*c-AA(QQ(slope)/j)*c
        beta = c*(1-AA(QQ(a+intercept)/j))
        assert alpha >= 0 and 18*alpha+beta >= 0
        if j > 1:
            assert 18*alpha+beta > 0
        checks.append({'j': j, 'alpha': str(alpha), 'gap_at_18_divided_by_18': str(18*alpha+beta)})
    results['3nn_n2_plus_sqrt_8_over_3_n_for_n_ge_18'] = checks
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-n', type=int, default=24)
    parser.add_argument('--timeout-ms', type=int, default=60000)
    args = parser.parse_args()
    results = {'assumptions': ['Lemma 7.2', 'Lemma 7.4', 'Lemma 7.7'],
               'asymptotic_arithmetic': asymptotic_arithmetic(), 'finite_2nn': []}
    destination = Path(__file__).with_name('local-results.json')
    for n, lower_bound in enumerate(PUBLISHED_2NN, 4):
        if n > args.max_n:
            break
        result = outer_structure_feasibility(n, lower_bound-1, args.timeout_ms)
        results['finite_2nn'].append(result)
        print(json.dumps(result), flush=True)
        destination.write_text(json.dumps(results, indent=2) + '\n')
        if result['status'] != 'unsat':
            raise RuntimeError('the claimed obstruction has not been verified')

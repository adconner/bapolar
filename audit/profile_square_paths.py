"""Exploratory timings of current square setup and truncated full squares.

No production implementation is changed. Timings are fresh per problem, with
native compilation warmed beforehand. ``--search`` also runs end-to-end exact
Z3 searches for the selected small cases; the default only profiles setup and
representative fixed algebra workloads.
"""
import argparse
from collections import Counter
import contextlib
import hashlib
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import QQ, PolynomialRing, matrix
from audit.support import ROOT, load_code
from audit.exact import ExactBinaryProgram
from multigraded_gb import _native
import square_cuts

code, namespace = load_code()
namespace['BinaryProgram'] = ExactBinaryProgram


def make_case(name):
    if name.startswith('M22'):
        n = 3 if name == 'M223' else 2
        problem = code.BorderApolarity(code.matrixmult_ti(2, 2, n))
        return problem, problem.zero, (9 if n == 3 else 7 if name.endswith('positive') else 6), \
            ((1, 1, 0),), ((2, 1, 0), (1, 2, 0)), ((2, 2, 0),), None
    R = PolynomialRing(QQ, 'a,b,c,d')
    a, b, c, d = R.gens()
    problem = code.BorderApolarity((a*c+b*d, (2, 2), matrix(QQ, 0, 4), []))
    a, b, c, d = problem.R0.gens()
    K = problem.R0.ideal(a*a-b*b, c*c-d*d)
    core = code.JDat(problem, K)
    R = problem.get_ring(1)
    a, b, c, d, t = R.gens()
    J = R.ideal(a*a-b*b, c*c-d*d, a*c-b*d+t*(a*d+b*c), a*d-b*c)
    return problem, core, 2, ((1, 1),), ((2, 1), (1, 2)), ((2, 2),), (J, 1)


def setup(name, squares):
    problem, data, rank, searched, checked, degrees, initial = make_case(name)
    construction = []
    original = square_cuts.add_square_constraints
    def traced(*args, **kwargs):
        result = original(*args, **kwargs)
        construction.append(result)
        return result
    square_cuts.add_square_constraints = traced
    try:
        with (ROOT/'audit'/('square-profile-setup-'+name+'.log')).open('w') as log, contextlib.redirect_stdout(log):
            start = perf_counter()
            lp = data.get_linear_program(rank, searched, checked, square_tests=degrees if squares else ())
            seconds = perf_counter()-start
    finally:
        square_cuts.add_square_constraints = original
    return dict(case=name, square_tests=squares, seconds=seconds,
                variables=lp.get_backend().ncols(), constraints=lp.get_backend().nrows(),
                square_construction=construction)


def square_stats(problem, Jxi, degrees):
    records = []
    original = namespace['multigraded_groebner_basis']

    def traced(ideal, dims, requested, **kwargs):
        stats = {}
        start = perf_counter()
        answer = original(ideal, dims, requested, statistics=stats, **kwargs)
        records.append(dict(seconds=perf_counter()-start, input_generators=len(ideal.gens()),
                            output_generators=len(answer), native=stats))
        return answer

    namespace['multigraded_groebner_basis'] = traced
    try:
        start = perf_counter()
        answer = code.square(problem, Jxi, degrees)
        elapsed = perf_counter()-start
    finally:
        namespace['multigraded_groebner_basis'] = original
    return answer, dict(seconds=elapsed, gb=records)


def m224():
    problem = code.BorderApolarity(code.matrixmult_ti(2, 2, 4))
    saved = json.loads((ROOT/'audit'/'M224-degree3-results.json').read_text())
    J = problem.R0.ideal([problem.R0(p) for p in saved['generators']])
    degrees = tuple((a, b, 4-a-b) for a in range(5) for b in range(5-a))
    B, stats = square_stats(problem, (J, 0), degrees)
    leading = [p.lm().exponents()[0] for p in B.gens() if p]
    pieces = []
    for degree in degrees:
        start = perf_counter()
        bound = int(problem.square_codimension_lower_bound(12, degree))
        bound_seconds = perf_counter()-start
        monomials = [p.exponents()[0] for p in problem.all_monomials(degree)]
        active = [e for e in leading if tuple(sum(e[a:b]) for a, b in
                  zip(problem.vixs, problem.vixs[1:])) == degree]
        # All contributing generators have total degree four, so no nontrivial
        # monomial multiple enters another total-degree-four component.
        quotient = len(monomials)-len(active)
        pieces.append(dict(degree=degree, ambient_dimension=len(monomials),
                           square_quotient_dimension=quotient, bound=bound,
                           bound_seconds=bound_seconds, passes=quotient >= bound))
    return dict(square=stats, pieces=pieces)


def search(name, squares):
    problem, core, rank, searched, checked, degrees, initial = make_case(name)
    square_calls = []
    original = namespace['square']

    def traced(ba, Jxi, tests=None):
        answer, stats = square_stats(ba, Jxi, tests)
        square_calls.append(stats)
        return answer

    namespace['square'] = traced
    try:
        with (ROOT/'audit'/('square-profile-search-'+name+'-'+str(squares)+'.log')).open('w') as log, contextlib.redirect_stdout(log):
            start = perf_counter()
            result = list(problem.get_ideals_for_tm(rank, searched, checked, Jxi=initial,
                mod=core, square_tests=degrees if squares else (), simplify_existing=False))
            seconds = perf_counter()-start
    finally:
        namespace['square'] = original
    return dict(case=name, square_tests=squares, seconds=seconds, candidates=len(result),
                parameter_histogram=dict(Counter(int(xi) for _, xi in result)),
                square_calls=len(square_calls), square_seconds=sum(s['seconds'] for s in square_calls),
                square_gb_calls=[s for call in square_calls for s in call['gb']])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--search', action='store_true')
    parser.add_argument('--case', action='append', default=[])
    parser.add_argument('--output', default='audit/square-profile-results.json')
    args = parser.parse_args()
    _native()
    result = dict(source_sha256={name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                                for name in ['bapolar.py', 'bapolar.texw', 'quiver_ip.py',
                                             'square_cuts.py']}, setup=[], search=[])
    path = ROOT/args.output
    for name in args.case or ['M222', 'M222_positive', 'M223', 'nonmonomial']:
        for enabled in (False, True):
            record = setup(name, enabled)
            result['setup'].append(record)
            print(json.dumps(record), flush=True)
            if args.search:
                record = search(name, enabled)
                result['search'].append(record)
                print(json.dumps(record), flush=True)
            path.write_text(json.dumps(result, indent=2)+'\n')
    result['M224_saved_ideal'] = m224()
    path.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result['M224_saved_ideal']), flush=True)

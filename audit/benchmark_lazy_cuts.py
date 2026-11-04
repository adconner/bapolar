"""End-to-end comparison of eager, callback, and solve/cut/resolve strategies.

Run with sage -python audit/benchmark_lazy_cuts.py --case M333. Results include
fresh quotient/cut construction and search, with native compilation warmed up.
An eager reference is always checked before comparing the optional strategies.
"""
import argparse
import contextlib
import hashlib
import json
from pathlib import Path
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import QQ, PolynomialRing, matrix
from sage.version import version as sage_version
import pyscipopt
from audit.support import ROOT, load_code, determinant_tensor

code, namespace = load_code()


def search_with_strategy(problem, rank, searched, checked, strategy, **options):
    """Keep historical hybrid/resolve experiments behind the private API."""
    if strategy == 'eager1':
        options['lp_interval_length_bound'] = 1
        strategy = 'eager'
    if strategy in ('eager', 'lazy'):
        return problem.get_ideals_for_tm(
            rank, searched, checked, backend='scip_'+strategy, **options)
    if strategy in ('hybrid', 'resolve'):
        return problem._get_ideals_for_tm(
            rank, searched, checked, backend='scip_lazy', cut_strategy=strategy, **options)
    raise ValueError('unknown audit cut strategy: '+str(strategy))


def problem_case(name):
    searched, checked = ((1, 1, 0),), ((2, 1, 0), (1, 2, 0))
    core = None
    if name.startswith('core_'):
        R = PolynomialRing(QQ, 'x,y,z')
        problem = code.BorderApolarity((R.gen(2)**2, (3,), matrix(QQ, 0, 3), []))
        x, y, z = problem.R0.gens()
        K = problem.R0.ideal(y*y, x*z, y*z-x*x) if name == 'core_bad' else problem.R0.ideal(x*y, x*z, y*z)
        core = code.JDat(problem, K)
        searched, checked, rank = ((1,),), ((2,),), 2
    else:
        info = determinant_tensor(code) if name == 'det3' else code.matrixmult_ti(*(
            (3, 3, 3) if name == 'M333' else (2, 2, 2)))
        problem = code.BorderApolarity(info)
        rank = 16 if name in ('M333', 'det3') else (7 if name == 'M222_positive' else 6)
    return problem, rank, searched, checked, core


def signatures(problem, families, searched):
    """Canonical actual QQ subspaces, checked independently of LP pivots."""
    answer = []
    for J in families:
        if problem.num_params(J):
            raise RuntimeError('benchmark signature requires parameter-free outputs')
        components = []
        for degree in searched:
            monomials = list(problem.all_monomials(degree, J.ring()))
            rows = []
            for p in J.gens():
                if not p:
                    continue
                difference = tuple(a-b for a, b in zip(degree, problem.polynomial_tm(p)))
                if min(difference) < 0:
                    continue
                for m in problem.all_monomials(difference, J.ring()):
                    q = p*m
                    rows.append([q.monomial_coefficient(n) for n in monomials])
            M = matrix(QQ, len(rows), len(monomials), rows).row_space().basis_matrix()
            components.append(tuple(tuple(str(c) for c in row) for row in M))
        answer.append(tuple(components))
    return tuple(sorted(answer))


def run(name, strategy, node_limit, repetition):
    statistics = {}
    log_path = ROOT/'audit'/('lazy-%s-%s-%d.log' % (name, strategy, repetition))
    with log_path.open('w') as log, contextlib.redirect_stdout(log):
        start = perf_counter()
        problem, rank, searched, checked, core = problem_case(name)
        families = list(search_with_strategy(
            problem, rank, searched, checked, strategy, mod=core,
            lp_interval_length_bound=1 if strategy == 'eager1' else code.oo,
            cut_node_limit=node_limit, cut_statistics=statistics))
        seconds = perf_counter()-start
        signature = signatures(problem, families, searched)
    result = {'case': name, 'strategy': strategy, 'repetition': repetition,
              'seconds': seconds, 'candidates': len(families),
              'signature_sha256': hashlib.sha256(repr(signature).encode()).hexdigest(),
              'statistics': statistics}
    print(json.dumps(result), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', action='append', choices=[
        'M222', 'M222_positive', 'M333', 'det3', 'core_bad', 'core_positive'])
    parser.add_argument('--strategy', action='append', choices=[
        'eager', 'eager1', 'lazy', 'hybrid', 'resolve'])
    parser.add_argument('--node-limit', type=int, default=64)
    parser.add_argument('--repeats', type=int, default=1)
    parser.add_argument('--output', default='audit/lazy-results.json')
    args = parser.parse_args()
    if args.node_limit < 0 or args.repeats < 1:
        parser.error('node limit must be nonnegative and repeats positive')
    # A root-infeasible model need not call the native basis routine at all,
    # so warm compilation explicitly as well as the SCIP wrapper.
    from multigraded_gb import _native
    _native()
    problem, rank, searched, checked, core = problem_case('M222')
    with open('/dev/null', 'w') as sink, contextlib.redirect_stdout(sink):
        list(problem.get_ideals_for_tm(rank, searched, checked))
    selected = args.strategy or ['eager', 'eager1', 'lazy', 'hybrid', 'resolve']
    strategies = ['eager']+[s for s in selected if s != 'eager']
    result = {'sage': sage_version, 'pyscipopt': pyscipopt.__version__,
              'node_limit_per_star': args.node_limit,
              'source_sha256': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                                for name in ('bapolar.py', 'misc.py', 'quiver_ip.py',
                                             'lazy_flag_cuts.py', 'lazy_combinatorics.py', 'scip_lazy.py')},
              'runs': []}
    path = ROOT/args.output
    for case in args.case or ['M222', 'M333', 'det3', 'core_bad', 'core_positive']:
        reference = None
        for repetition in range(args.repeats):
            for strategy in strategies:
                run_result = run(case, strategy, args.node_limit, repetition)
                if reference is None:
                    reference = run_result['signature_sha256']
                if run_result['signature_sha256'] != reference:
                    raise AssertionError('%s %s changed the actual output subspaces' % (case, strategy))
                result['runs'].append(run_result)
                path.write_text(json.dumps(result, indent=2)+'\n')

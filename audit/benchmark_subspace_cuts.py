"""Compare full searches with bounded intrinsic intersection dimensions."""
import argparse
import contextlib
import hashlib
import json
from pathlib import Path
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import QQ, PolynomialRing, matrix
from audit.benchmark_lazy_cuts import code, problem_case, signatures, search_with_strategy
from audit.support import ROOT


def case_data(name):
    if name != 'core_jordan':
        return problem_case(name)
    R = PolynomialRing(QQ, 'x,y,z')
    x, y, z = R.gens()
    problem = code.BorderApolarity(((x+y)**3, (3,), matrix(QQ, 0, 3), []))
    x, y, z = problem.R0.gens()
    core = code.JDat(problem, problem.R0.ideal((x-y)**2-y*z, (x-y)*z, z*z))
    return problem, 2, ((1,),), ((2,),), core


def run(name, strategy, budget, repetition):
    stats = {}
    log = ROOT/'audit'/('subspaces-%s-%s-%d-%d.log' % (name, strategy, budget, repetition))
    with log.open('w') as stream, contextlib.redirect_stdout(stream):
        start = perf_counter()
        problem, rank, searched, checked, core = case_data(name)
        families = list(search_with_strategy(
            problem, rank, searched, checked, strategy, mod=core,
            cut_node_limit=32, subspace_budget=budget, cut_statistics=stats))
        seconds = perf_counter()-start
        signature = hashlib.sha256(repr(signatures(problem, families, searched)).encode()).hexdigest()
    result = dict(case=name, strategy=strategy, subspace_budget=budget,
                  repetition=repetition, seconds=seconds, candidates=len(families),
                  signature_sha256=signature, statistics=stats)
    print(json.dumps(result), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', action='append', choices=[
        'M222', 'M333', 'det3', 'core_bad', 'core_positive', 'core_jordan'])
    parser.add_argument('--budget', action='append', type=int)
    parser.add_argument('--strategy', action='append', choices=['eager', 'hybrid'])
    parser.add_argument('--repeats', type=int, default=1)
    parser.add_argument('--output', default='audit/subspace-results.json')
    args = parser.parse_args()
    if args.repeats < 1 or any(b < 0 for b in (args.budget or [])):
        parser.error('budgets must be nonnegative and repeats positive')
    from multigraded_gb import _native
    _native()
    with open('/dev/null', 'w') as sink, contextlib.redirect_stdout(sink):
        problem, rank, searched, checked, core = case_data('M222')
        list(problem.get_ideals_for_tm(rank, searched, checked))
    result = dict(node_limit_per_star=32, runs=[],
                  source_sha256={name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                                 for name in ('bapolar.texw', 'misc.py', 'quiver_ip.py',
                                              'lazy_flag_cuts.py', 'lazy_combinatorics.py',
                                              'scip_lazy.py', 'subspace_cuts.py', 'quiver_maps.py')})
    path = ROOT/args.output
    for case in args.case or ['M222', 'M333', 'det3', 'core_bad', 'core_positive', 'core_jordan']:
        reference = None
        configurations = [('eager', 0)]+[(strategy, budget)
            for strategy in args.strategy or ['eager', 'hybrid']
            for budget in args.budget or [0, 4, 16] if (strategy, budget) != ('eager', 0)]
        for repetition in range(args.repeats):
            for strategy, budget in configurations:
                row = run(case, strategy, budget, repetition)
                if reference is None:
                    reference = row['signature_sha256']
                if row['signature_sha256'] != reference:
                    raise AssertionError('intrinsic cuts changed the actual rational candidates')
                result['runs'].append(row)
                path.write_text(json.dumps(result, indent=2)+'\n')

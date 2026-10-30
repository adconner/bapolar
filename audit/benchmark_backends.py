"""Compare SCIP and Z3 feasibility in otherwise identical eager searches.

Run with sage -python audit/benchmark_backends.py. Each run constructs a fresh
problem, uses the same cut policy, and checks the actual output subspaces.
Backend timings include construction, feasibility queries, and bound changes;
the remaining wall time includes cut generation and polynomial arithmetic.
SCIP remains the LP solver used to remove redundant cuts in both variants.
"""
import argparse
from collections import defaultdict
import contextlib
import hashlib
import json
from pathlib import Path
import statistics
import sys
from time import perf_counter
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pyscipopt
from sage.version import version as sage_version
import z3
from audit.benchmark_lazy_cuts import code, namespace, problem_case, signatures
from audit.support import ROOT
from z3_backend import Z3BinaryProgram


SCIPBinaryProgram = code.BinaryProgram


def measured_backend(base, metrics):
    class Measured(base):
        def __init__(self, lp):
            metrics['variables'] = lp.get_backend().ncols()
            metrics['constraints'] = lp.get_backend().nrows()
            start = perf_counter()
            super().__init__(lp)
            metrics['construction_seconds'] += perf_counter()-start

        def feasible(self):
            start = perf_counter()
            answer = super().feasible()
            metrics['feasibility_seconds'] += perf_counter()-start
            metrics['checks'] += 1
            metrics['sat' if answer else 'unsat'] += 1
            return answer

        def set_min(self, key, value):
            start = perf_counter()
            super().set_min(key, value)
            metrics['bound_seconds'] += perf_counter()-start

        def set_max(self, key, value):
            start = perf_counter()
            super().set_max(key, value)
            metrics['bound_seconds'] += perf_counter()-start

    return Measured


def run(case, backend, strength, repetition):
    metrics = defaultdict(float)
    base = SCIPBinaryProgram if backend == 'SCIP' else Z3BinaryProgram
    measured = measured_backend(base, metrics)
    instrument = (patch.dict(namespace, BinaryProgram=measured) if backend == 'SCIP'
                  else patch('z3_backend.Z3BinaryProgram', measured))
    log_path = ROOT/'audit'/('backends-%s-%s-%s-%d.log' %
                            (case, backend, strength, repetition))
    with instrument, log_path.open('w') as stream, contextlib.redirect_stdout(stream):
        start = perf_counter()
        problem, rank, searched, checked, core = problem_case(case)
        families = list(problem.get_ideals_for_tm(
            rank, searched, checked, mod=core,
            backend='scip_eager' if backend == 'SCIP' else 'z3',
            lp_interval_length_bound=1 if strength == 'one' else code.oo))
        total = perf_counter()-start
        signature = signatures(problem, families, searched)
    backend_seconds = sum(metrics[name] for name in
                          ('construction_seconds', 'feasibility_seconds', 'bound_seconds'))
    row = dict(case=case, backend=backend, strength=strength,
               repetition=repetition, seconds=total,
               backend_seconds=backend_seconds,
               other_seconds=total-backend_seconds,
               candidates=len(families),
               signature_sha256=hashlib.sha256(repr(signature).encode()).hexdigest(),
               metrics=dict(metrics))
    print(json.dumps(row), flush=True)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', action='append', choices=[
        'M222', 'M222_positive', 'M333', 'det3', 'core_bad', 'core_positive'])
    parser.add_argument('--strength', action='append', choices=['default', 'one'])
    parser.add_argument('--repeats', type=int, default=2)
    parser.add_argument('--output', default='audit/backend-results.json')
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error('repeats must be positive')

    from multigraded_gb import _native
    _native()
    # Exclude initial native compilation and solver startup from the timings.
    for backend in ('scip_eager', 'z3'):
        with open('/dev/null', 'w') as sink, contextlib.redirect_stdout(sink):
            problem, rank, searched, checked, core = problem_case('M222')
            list(problem.get_ideals_for_tm(rank, searched, checked, backend=backend))

    model = pyscipopt.Model()
    model.hideOutput()
    result = dict(sage=sage_version, pyscipopt=pyscipopt.__version__,
                  scip='.'.join(str(getattr(model, method)()) for method in
                                ('getMajorVersion', 'getMinorVersion', 'getTechVersion')),
                  z3=z3.get_version_string(), runs=[],
                  source_sha256={name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                                 for name in ('bapolar.texw', 'misc.py', 'quiver_ip.py',
                                              'z3_backend.py', 'audit/benchmark_backends.py')})
    path = ROOT/args.output
    for case in args.case or ['M222', 'M333', 'det3']:
        reference = None
        for strength in args.strength or ['default', 'one']:
            for repetition in range(args.repeats):
                order = ('SCIP', 'Z3') if repetition % 2 == 0 else ('Z3', 'SCIP')
                pair = []
                for backend in order:
                    row = run(case, backend, strength, repetition)
                    if reference is None:
                        reference = row['signature_sha256']
                    if row['signature_sha256'] != reference:
                        raise AssertionError('backend or cut policy changed actual subspaces')
                    result['runs'].append(row)
                    pair.append(row)
                    path.write_text(json.dumps(result, indent=2)+'\n')
                for name in ('variables', 'constraints', 'checks', 'sat', 'unsat'):
                    if pair[0]['metrics'].get(name, 0) != pair[1]['metrics'].get(name, 0):
                        raise AssertionError('backends followed different searches: '+name)

    for case in args.case or ['M222', 'M333', 'det3']:
        for strength in args.strength or ['default', 'one']:
            for backend in ('SCIP', 'Z3'):
                rows = [row for row in result['runs'] if
                        (row['case'], row['strength'], row['backend']) ==
                        (case, strength, backend)]
                print(case, strength, backend,
                      'median total', statistics.median(row['seconds'] for row in rows),
                      'median backend', statistics.median(row['backend_seconds'] for row in rows),
                      flush=True)


if __name__ == '__main__':
    main()

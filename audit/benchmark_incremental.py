"""Compare cached and cold SCIP feasibility in otherwise identical searches.

Run with Sage from the repository root, for example::

    sage -python audit/benchmark_incremental.py --case core_positive \
        --backend scip_eager --strength default --repeats 1

Both variants use the same adapter and cut settings. ``reuse=False`` disables
the assignment/conflict caches and deferred bound synchronization. Each run
builds a fresh tensor problem; only native compilation and solver startup are
warmed. Candidate counts and canonical component signatures must agree.
Both use conflict_policy='cache' to isolate the original bounded caches;
benchmark_conflicts.py separately measures persistent probe learning.

An eager pair must also make the same outer feasibility queries. Lazy cut
discovery can depend on which feasible incumbent is reused, so its query
counts are compared and reported rather than required to coincide.
"""
import argparse
from collections import defaultdict
import contextlib
import hashlib
import json
from pathlib import Path
import platform
import statistics
import sys
from time import perf_counter
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pyscipopt
from sage.version import version as sage_version

from audit.benchmark_lazy_cuts import code, namespace, problem_case, signatures
from audit.support import ROOT


COUNTERS = ('solves', 'witness_hits', 'conflict_hits', 'transform_resets')
SOURCE_FILES = (
    'bapolar.py', 'misc.py', 'scip_incremental.py',
    'scip_lazy.py', 'lazy_combinatorics.py', 'lazy_flag_cuts.py',
    'quiver_ip.py', 'square_cuts.py', 'subspace_cuts.py', 'quiver_maps.py',
    'multigraded_gb.py', '_multigraded_gb.pyx', 'tensors.py', 'symmetry.py',
    'audit/support.py', 'audit/benchmark_lazy_cuts.py',
    'audit/benchmark_incremental.py',
)


def measured_adapter(base, reuse, metrics, solver_statistics, trace):
    """Instrument the real constructor; retain each instance's own counters."""
    class Measured(base):
        def __init__(self, *args, **kwargs):
            lp = args[0] if args else kwargs['lp']
            metrics['models'] += 1
            metrics['variables'] += lp.get_backend().ncols()
            metrics['constraints'] += lp.get_backend().nrows()
            # LazyBinaryProgram also permits statistics as its third positional
            # argument. Preserve a supplied oracle statistics dictionary.
            if len(args) > 2:
                args = list(args)
                instance_statistics = args[2]
                if instance_statistics is None:
                    instance_statistics = args[2] = {}
            else:
                instance_statistics = kwargs.get('statistics')
                if instance_statistics is None:
                    instance_statistics = {}
                kwargs['statistics'] = instance_statistics
            solver_statistics.append(instance_statistics)
            kwargs['reuse'] = reuse
            kwargs['conflict_policy'] = 'cache'
            start = perf_counter()
            try:
                super().__init__(*args, **kwargs)
            finally:
                metrics['construction_seconds'] += perf_counter()-start

        def feasible(self):
            start = perf_counter()
            try:
                answer = super().feasible()
            finally:
                metrics['feasibility_seconds'] += perf_counter()-start
            metrics['checks'] += 1
            metrics['sat' if answer else 'unsat'] += 1
            trace.update(b'T' if answer else b'F')
            return answer

        def set_min(self, key, value):
            start = perf_counter()
            try:
                return super().set_min(key, value)
            finally:
                metrics['lower_bound_updates'] += 1
                metrics['bound_seconds'] += perf_counter()-start

        def set_max(self, key, value):
            start = perf_counter()
            try:
                return super().set_max(key, value)
            finally:
                metrics['upper_bound_updates'] += 1
                metrics['bound_seconds'] += perf_counter()-start

    return Measured


def run(case, backend, strength, repetition, reuse, log_directory):
    from scip_lazy import LazyBinaryProgram

    metrics, records, trace = defaultdict(float), [], hashlib.sha256()
    base = code.BinaryProgram if backend == 'scip_eager' else LazyBinaryProgram
    measured = measured_adapter(base, reuse, metrics, records, trace)
    instrument = (patch.dict(namespace, BinaryProgram=measured)
                  if backend == 'scip_eager'
                  else patch('scip_lazy.LazyBinaryProgram', measured))
    variant = 'incremental' if reuse else 'cold'
    log_path = log_directory / ('%s-%s-%s-%s-%d.log' %
                                (case, backend, strength, variant, repetition))
    with instrument, log_path.open('w') as stream, contextlib.redirect_stdout(stream):
        start = perf_counter()
        problem, rank, searched, checked, core = problem_case(case)
        families = list(problem.get_ideals_for_tm(
            rank, searched, checked, mod=core, backend=backend,
            lp_interval_length_bound=1 if strength == 'one' else code.oo))
        seconds = perf_counter()-start
        signature = signatures(problem, families, searched)
    if not records:
        raise AssertionError('the selected native adapter was not constructed')
    counters = {name: sum(record.get(name, 0) for record in records)
                for name in COUNTERS}
    adapter_seconds = sum(metrics[name] for name in
                          ('construction_seconds', 'feasibility_seconds', 'bound_seconds'))
    row = dict(case=case, backend=backend, strength=strength,
               repetition=repetition, variant=variant, reuse=reuse,
               seconds=seconds, adapter_seconds=adapter_seconds,
               other_seconds=seconds-adapter_seconds,
               candidates=len(families),
               signature_sha256=hashlib.sha256(repr(signature).encode()).hexdigest(),
               query_trace_sha256=trace.hexdigest(),
               counters=counters, metrics=dict(metrics),
               solver_statistics=[dict(record) for record in records],
               log=str(log_path))
    print(json.dumps(row), flush=True)
    return row


def compare_pair(rows):
    cold = next(row for row in rows if not row['reuse'])
    incremental = next(row for row in rows if row['reuse'])
    for name in ('candidates', 'signature_sha256'):
        if cold[name] != incremental[name]:
            raise AssertionError('cache reuse changed actual candidates: '+name)
    for name in ('models', 'variables', 'constraints'):
        if cold['metrics'].get(name, 0) != incremental['metrics'].get(name, 0):
            raise AssertionError('cache variants constructed different models: '+name)
    query_counts = ('checks', 'sat', 'unsat', 'lower_bound_updates', 'upper_bound_updates')
    same_queries = (cold['query_trace_sha256'] == incremental['query_trace_sha256'] and
                    all(cold['metrics'].get(name, 0) == incremental['metrics'].get(name, 0)
                        for name in query_counts))
    if cold['backend'] == 'scip_eager' and not same_queries:
        raise AssertionError('eager cache variants followed different searches')
    return dict(case=cold['case'], backend=cold['backend'], strength=cold['strength'],
                repetition=cold['repetition'], same_queries=same_queries,
                cold_over_incremental=cold['seconds']/incremental['seconds'],
                solves_saved=cold['counters']['solves']-incremental['counters']['solves'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', action='append', choices=['M333', 'det3', 'core_positive'])
    parser.add_argument('--backend', action='append', choices=['scip_eager', 'scip_lazy'])
    parser.add_argument('--strength', action='append', choices=['default', 'one'])
    parser.add_argument('--repeats', type=int, default=2)
    parser.add_argument('--output', default='/tmp/bapolar-incremental-results.json')
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error('repeats must be positive')
    cases = args.case or ['M333', 'det3', 'core_positive']
    backends = args.backend or ['scip_eager', 'scip_lazy']
    strengths = args.strength or ['default', 'one']
    path = Path(args.output).expanduser()
    if not path.is_absolute():
        path = ROOT/path
    path.parent.mkdir(parents=True, exist_ok=True)
    log_directory = path.parent/(path.stem+'-logs')
    log_directory.mkdir(parents=True, exist_ok=True)

    from multigraded_gb import _native
    _native()
    # Warm each selected adapter, including its cold implementation, outside
    # the measurements. The actual timed runs still use fresh problems.
    for backend in backends:
        base = (code.BinaryProgram if backend == 'scip_eager'
                else __import__('scip_lazy', fromlist=['LazyBinaryProgram']).LazyBinaryProgram)
        for reuse in (False, True):
            instrument = (patch.dict(namespace, BinaryProgram=measured_adapter(
                base, reuse, defaultdict(float), [], hashlib.sha256()))
                if backend == 'scip_eager'
                else patch('scip_lazy.LazyBinaryProgram', measured_adapter(
                    base, reuse, defaultdict(float), [], hashlib.sha256())))
            with instrument, open('/dev/null', 'w') as sink, contextlib.redirect_stdout(sink):
                problem, rank, searched, checked, core = problem_case('M222')
                list(problem.get_ideals_for_tm(rank, searched, checked, mod=core,
                                              backend=backend))

    model = pyscipopt.Model()
    model.hideOutput()
    result = dict(
        sage=sage_version, python=platform.python_version(), pyscipopt=pyscipopt.__version__,
        scip='.'.join(str(getattr(model, method)()) for method in
                      ('getMajorVersion', 'getMinorVersion', 'getTechVersion')),
        repeats=args.repeats, cases=cases, backends=backends, strengths=strengths,
        lazy_note='Cached incumbents can change bounded lazy-cut discovery and query counts.',
        source_sha256={name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                       for name in SOURCE_FILES}, runs=[], pairs=[])
    del model
    for case in cases:
        reference_signature = None
        for backend in backends:
            for strength in strengths:
                for repetition in range(args.repeats):
                    pair = []
                    for reuse in ((False, True) if repetition % 2 == 0 else (True, False)):
                        row = run(case, backend, strength, repetition, reuse, log_directory)
                        result['runs'].append(row)
                        pair.append(row)
                        # Save the full evidence before checking agreement.
                        path.write_text(json.dumps(result, indent=2)+'\n')
                        if reference_signature is None:
                            reference_signature = row['signature_sha256']
                        if row['signature_sha256'] != reference_signature:
                            raise AssertionError('backend or cut strength changed actual candidates')
                    comparison = compare_pair(pair)
                    result['pairs'].append(comparison)
                    path.write_text(json.dumps(result, indent=2)+'\n')
                    print(json.dumps(dict(comparison=comparison)), flush=True)

    result['source_sha256_end'] = {
        name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
        for name in SOURCE_FILES}
    result['sources_unchanged'] = result['source_sha256_end'] == result['source_sha256']
    path.write_text(json.dumps(result, indent=2)+'\n')
    if not result['sources_unchanged']:
        changed = [name for name in SOURCE_FILES
                   if result['source_sha256_end'][name] != result['source_sha256'][name]]
        raise RuntimeError('sources changed during the benchmark: '+', '.join(changed))

    for case in cases:
        for backend in backends:
            for strength in strengths:
                for reuse in (False, True):
                    rows = [row for row in result['runs']
                            if (row['case'], row['backend'], row['strength'], row['reuse']) ==
                            (case, backend, strength, reuse)]
                    print(case, backend, strength, 'incremental' if reuse else 'cold',
                          'median total', statistics.median(row['seconds'] for row in rows),
                          'median solves', statistics.median(row['counters']['solves'] for row in rows),
                          flush=True)
    print('Results:', path, flush=True)


if __name__ == '__main__':
    main()

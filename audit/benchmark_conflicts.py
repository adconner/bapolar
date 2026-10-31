"""Compare reusable conflict policies with common SCIP witness reuse.

Run with Sage from the repository root, for example::

    sage -python audit/benchmark_conflicts.py --case core_positive \
        --backend scip_eager --strength default --repeats 1

Each run constructs a fresh problem with reuse=True and one conflict_policy:
none, cache, probe, or minimize. The same conflict_budget and native clause row
limit are passed to every adapter. Larger proved clauses remain reusable as
bitmask implications. Use --conflict-row-limit unlimited to install every
learned clause. Native compilation and adapter startup are warmed before timing.
Candidate counts and canonical component signatures must agree across policies.

Outer feasible/probe_ones requests are counted once. Nested feasibility calls
used by a probe or minimizer are excluded from that query trace; their native
solves and timings remain in the adapter statistics. Eager policies must have
the same outer query results and bound operations. Lazy incumbent choices can
change discovered flag cuts, so lazy query agreement is reported separately.
"""
import argparse
from collections import defaultdict
import contextlib
import hashlib
import inspect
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


POLICIES = ('none', 'cache', 'probe', 'minimize')
EXPECTED_CANDIDATES = {'M333': 8, 'det3': 4, 'core_positive': 2}
SOURCE_FILES = (
    'bapolar.py', 'misc.py', 'scip_incremental.py', 'scip_lazy.py', 'z3_backend.py',
    'lazy_combinatorics.py', 'lazy_flag_cuts.py', 'quiver_ip.py',
    'square_cuts.py', 'subspace_cuts.py', 'quiver_maps.py',
    'multigraded_gb.py', '_multigraded_gb.pyx', 'tensors.py', 'symmetry.py',
    'audit/support.py', 'audit/benchmark_lazy_cuts.py',
    'audit/benchmark_conflicts.py',
)


def source_hashes():
    return {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
            for name in SOURCE_FILES}


def measured_adapter(base, policy, budget, row_limit, metrics, records, trace):
    """Separate outer requests from work performed inside conflict probes."""
    parameters = tuple(inspect.signature(base.__init__).parameters)
    statistics_index = parameters.index('statistics')-1

    class Measured(base):
        def __init__(self, *args, **kwargs):
            lp = args[0] if args else kwargs['lp']
            metrics['models'] += 1
            metrics['variables'] += lp.get_backend().ncols()
            metrics['constraints'] += lp.get_backend().nrows()
            if len(args) > statistics_index:
                args = list(args)
                record = args[statistics_index]
                if record is None:
                    record = args[statistics_index] = {}
            else:
                record = kwargs.get('statistics')
                if record is None:
                    record = {}
                kwargs['statistics'] = record
            records.append(record)
            kwargs.update(reuse=True, conflict_policy=policy, conflict_budget=budget,
                          conflict_row_limit=row_limit)
            # Any setup work belongs to construction rather than the outer
            # search's request/operation trace.
            self._benchmark_depth = 1
            start = perf_counter()
            try:
                super().__init__(*args, **kwargs)
            finally:
                metrics['construction_seconds'] += perf_counter()-start
                self._benchmark_depth = 0

        def _benchmark_query(self, method, function, args, kwargs):
            outer = self._benchmark_depth == 0
            self._benchmark_depth += 1
            start = perf_counter()
            try:
                answer = function(*args, **kwargs)
            finally:
                self._benchmark_depth -= 1
                if outer:
                    metrics['query_seconds'] += perf_counter()-start
            if outer:
                metrics['queries'] += 1
                metrics[method+'_queries'] += 1
                metrics['sat' if answer else 'unsat'] += 1
                metrics[method+('_sat' if answer else '_unsat')] += 1
                trace.update((method+('=T;' if answer else '=F;')).encode())
            return answer

        def feasible(self, *args, **kwargs):
            return self._benchmark_query('feasible', super().feasible, args, kwargs)

        def probe_ones(self, *args, **kwargs):
            return self._benchmark_query('probe', super().probe_ones, args, kwargs)

        def _benchmark_bound(self, method, function, key, value):
            outer = self._benchmark_depth == 0
            start = perf_counter()
            try:
                return function(key, value)
            finally:
                if outer:
                    metrics['bound_seconds'] += perf_counter()-start
                    metrics[method+'_updates'] += 1
                    # Positions are immutable within the copied problem and
                    # avoid polynomial formatting in the measured hot path.
                    trace.update(('%s:%d:%d;' %
                                  (method, self._positions[key], int(value))).encode())

        def set_min(self, key, value):
            return self._benchmark_bound('lower', super().set_min, key, value)

        def set_max(self, key, value):
            return self._benchmark_bound('upper', super().set_max, key, value)

    return Measured


def instrumentation(backend, policy, budget, row_limit, metrics, records, trace):
    from scip_lazy import LazyBinaryProgram

    base = code.BinaryProgram if backend == 'scip_eager' else LazyBinaryProgram
    measured = measured_adapter(base, policy, budget, row_limit, metrics, records, trace)
    return (patch.dict(namespace, BinaryProgram=measured)
            if backend == 'scip_eager'
            else patch('scip_lazy.LazyBinaryProgram', measured))


def run(case, backend, strength, repetition, policy, budget, row_limit, log_directory):
    metrics, records, trace = defaultdict(float), [], hashlib.sha256()
    log_path = log_directory/('%s-%s-%s-%s-%d.log' %
                              (case, backend, strength, policy, repetition))
    instrument = instrumentation(backend, policy, budget, row_limit, metrics, records, trace)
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
    counters = defaultdict(float)
    for record in records:
        for name, value in record.items():
            if isinstance(value, (int, float)):
                counters[name] += value
    adapter_seconds = sum(metrics[name] for name in
                          ('construction_seconds', 'query_seconds', 'bound_seconds'))
    row = dict(
        case=case, backend=backend, strength=strength, repetition=repetition,
        conflict_policy=policy, conflict_budget=budget, conflict_row_limit=row_limit,
        witness_reuse=True,
        seconds=seconds, adapter_seconds=adapter_seconds,
        other_seconds=seconds-adapter_seconds, candidates=len(families),
        signature_sha256=hashlib.sha256(repr(signature).encode()).hexdigest(),
        query_trace_sha256=trace.hexdigest(), metrics=dict(metrics),
        counters=dict(counters),
        minimization={name: value for name, value in counters.items() if 'minim' in name},
        nogoods={name: value for name, value in counters.items()
                 if 'nogood' in name or ('conflict' in name and 'minim' not in name)},
        solver_statistics=[dict(record) for record in records], log=str(log_path))
    print(json.dumps(row), flush=True)
    return row


def compare_group(rows):
    baseline = next((row for row in rows if row['conflict_policy'] == 'cache'), rows[0])
    comparisons = []
    for row in rows:
        for name in ('candidates', 'signature_sha256'):
            if row[name] != baseline[name]:
                raise AssertionError('conflict policy changed actual candidates: '+name)
        for name in ('models', 'variables', 'constraints'):
            if row['metrics'].get(name, 0) != baseline['metrics'].get(name, 0):
                raise AssertionError('conflict policies constructed different models: '+name)
        query_counts = ('queries', 'sat', 'unsat', 'feasible_queries', 'probe_queries',
                        'lower_updates', 'upper_updates')
        same_queries = (
            row['query_trace_sha256'] == baseline['query_trace_sha256'] and
            all(row['metrics'].get(name, 0) == baseline['metrics'].get(name, 0)
                for name in query_counts))
        if row['backend'] == 'scip_eager' and not same_queries:
            raise AssertionError('eager conflict policies followed different outer queries')
        comparisons.append(dict(
            case=row['case'], backend=row['backend'], strength=row['strength'],
            repetition=row['repetition'], baseline_policy=baseline['conflict_policy'],
            conflict_policy=row['conflict_policy'], same_queries=same_queries,
            baseline_over_policy=baseline['seconds']/row['seconds'],
            solves_saved=baseline['counters'].get('solves', 0)-row['counters'].get('solves', 0)))
    return comparisons


def parse_row_limit(value):
    if value.lower() == 'unlimited':
        return None
    try:
        limit = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError('row limit must be a nonnegative integer or unlimited')
    if limit < 0:
        raise argparse.ArgumentTypeError('row limit must be a nonnegative integer or unlimited')
    return limit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', action='append', choices=tuple(EXPECTED_CANDIDATES))
    parser.add_argument('--backend', action='append', choices=['scip_eager', 'scip_lazy'])
    parser.add_argument('--policy', action='append', choices=POLICIES)
    parser.add_argument('--strength', action='append', choices=['default', 'one'])
    parser.add_argument('--conflict-budget', type=int, default=8)
    parser.add_argument('--conflict-row-limit', type=parse_row_limit, default=32,
                        metavar='N|unlimited',
                        help='maximum literal count installed as a native clause (default: 32)')
    parser.add_argument('--repeats', type=int, default=2)
    parser.add_argument('--output', default='/tmp/bapolar-conflict-results.json')
    args = parser.parse_args()
    if args.repeats < 1 or args.conflict_budget < 0:
        parser.error('repeats must be positive and conflict budget nonnegative')
    cases = tuple(dict.fromkeys(args.case or EXPECTED_CANDIDATES))
    backends = tuple(dict.fromkeys(args.backend or ['scip_eager', 'scip_lazy']))
    policies = tuple(dict.fromkeys(args.policy or POLICIES))
    strengths = tuple(dict.fromkeys(args.strength or ['default', 'one']))
    path = Path(args.output).expanduser()
    if not path.is_absolute():
        path = ROOT/path
    path.parent.mkdir(parents=True, exist_ok=True)
    log_directory = path.parent/(path.stem+'-logs')
    log_directory.mkdir(parents=True, exist_ok=True)
    starting_hashes = source_hashes()

    from multigraded_gb import _native
    _native()
    for backend in backends:
        for policy in policies:
            instrument = instrumentation(
                backend, policy, args.conflict_budget, args.conflict_row_limit,
                defaultdict(float), [], hashlib.sha256())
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
        repeats=args.repeats, cases=cases, backends=backends, policies=policies,
        strengths=strengths, conflict_budget=args.conflict_budget,
        conflict_row_limit=args.conflict_row_limit, witness_reuse=True,
        timing_scope='Fresh end-to-end searches; native compilation and adapter startup warmed.',
        query_scope='Outer feasible/probe_ones requests; nested minimization queries excluded.',
        lazy_note='Incumbent choices can change bounded flag-cut discovery and outer queries.',
        source_sha256=starting_hashes, runs=[], comparisons=[])
    del model
    for case in cases:
        reference_signature = None
        for backend in backends:
            for strength in strengths:
                for repetition in range(args.repeats):
                    group = []
                    order = policies if repetition % 2 == 0 else tuple(reversed(policies))
                    for policy in order:
                        row = run(case, backend, strength, repetition, policy,
                                  args.conflict_budget, args.conflict_row_limit, log_directory)
                        result['runs'].append(row)
                        group.append(row)
                        path.write_text(json.dumps(result, indent=2)+'\n')
                        if row['candidates'] != EXPECTED_CANDIDATES[case]:
                            raise AssertionError('candidate count disagrees with the saved independent case')
                        if reference_signature is None:
                            reference_signature = row['signature_sha256']
                        if row['signature_sha256'] != reference_signature:
                            raise AssertionError('backend, strength, or conflict policy changed candidates')
                    comparisons = compare_group(group)
                    result['comparisons'].extend(comparisons)
                    path.write_text(json.dumps(result, indent=2)+'\n')
                    for comparison in comparisons:
                        print(json.dumps(dict(comparison=comparison)), flush=True)

    result['source_sha256_end'] = source_hashes()
    result['sources_unchanged'] = result['source_sha256_end'] == starting_hashes
    path.write_text(json.dumps(result, indent=2)+'\n')
    if not result['sources_unchanged']:
        changed = [name for name in SOURCE_FILES
                   if result['source_sha256_end'][name] != starting_hashes[name]]
        raise RuntimeError('sources changed during the benchmark: '+', '.join(changed))
    for case in cases:
        for backend in backends:
            for strength in strengths:
                for policy in policies:
                    rows = [row for row in result['runs']
                            if (row['case'], row['backend'], row['strength'], row['conflict_policy']) ==
                            (case, backend, strength, policy)]
                    print(case, backend, strength, policy,
                          'median total', statistics.median(row['seconds'] for row in rows),
                          'median solves', statistics.median(row['counters'].get('solves', 0)
                                                            for row in rows), flush=True)
    print('Results:', path, flush=True)


if __name__ == '__main__':
    main()

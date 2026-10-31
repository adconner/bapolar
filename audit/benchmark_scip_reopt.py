"""Replay actual eager-search queries with three native SCIP reuse policies.

Run with ``sage -python audit/benchmark_scip_reopt.py --case M333``.
``--case det3 --strength one --repeats 2`` selects another workload;
``--smoke-only`` checks all binary bounds with interleaved integer auxiliaries.
Output and collection logs default to /tmp, preserving historical results.

SCIP reoptimization permits objective changes and shrinking feasible regions,
not bound relaxation. The experimental penalty policy therefore NEVER changes
native bounds. For temporary fixings L (one) and Z (zero), it minimizes
sum_Z x - sum_L x; the requested branch is feasible iff the optimum is -|L|.
This is a different formulation, not a freeReoptSolve replacement for
freeTransform. It uses no callbacks and is not a production search backend.

Timings concern replayed feasibility queries only, excluding common cut/chart
construction. The expected answers come from a real scip_eager search; a
separate exhaustive smoke provides an independent small-instance oracle.
"""
import argparse
from collections import Counter
import contextlib
import hashlib
import itertools
import json
from pathlib import Path
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import MixedIntegerLinearProgram
from sage.version import version as sage_version
import pyscipopt
from pyscipopt import quicksum

from audit.support import ROOT, determinant_tensor, load_code
from scip_incremental import SCIPBinaryProgram, copy_binary_model


REFERENCES = [
    'https://scipopt.org/doc/html/REOPT.php',
    'https://scipopt.org/doc/html/group__PublicReoptimizationMethods.php',
    'https://github.com/scipopt/scip/issues/95',
    'https://github.com/scipopt/PySCIPOpt/blob/v6.3.0/tests/test_reopt.py',
]
STRATEGIES = ('hard_bound_fresh', 'penalty_reopt', 'cached_bounds')
SOURCES = ('bapolar.py', 'misc.py', 'quiver_ip.py',
           'scip_incremental.py', 'audit/benchmark_scip_reopt.py')


def source_hashes():
    return {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
            for name in SOURCES}


def collect_trace(case, strength, log_path):
    """Instrument the public eager adapter, preserving its actual answers."""
    code, namespace = load_code()
    programs, trace = [], []

    class TracingProgram(SCIPBinaryProgram):
        def __init__(self, lp):
            super().__init__(lp, conflict_policy='cache')
            programs.append(lp)

        def feasible(self):
            answer = super().feasible()
            trace.append((tuple(self.get_min(key) for key in self._keys),
                          tuple(self.get_max(key) for key in self._keys), answer))
            return answer

    namespace['BinaryProgram'] = TracingProgram
    with log_path.open('w') as log, contextlib.redirect_stdout(log):
        started = perf_counter()
        info = (code.matrixmult_ti(3, 3, 3) if case == 'M333'
                else determinant_tensor(code))
        problem = code.BorderApolarity(info, backend='scip_eager')
        families = list(problem.get_ideals_for_tm(
            16, ((1, 1, 0),), ((2, 1, 0), (1, 2, 0)),
            backend='scip_eager',
            lp_interval_length_bound=1 if strength == 'one' else code.oo))
        seconds = perf_counter()-started
    if len(programs) != 1:
        raise RuntimeError('the workload no longer uses exactly one pivot model')
    expected_count = 8 if case == 'M333' else 4
    if len(families) != expected_count:
        raise AssertionError((case, len(families), expected_count))
    lp = programs[0]
    return lp, trace, dict(case=case, strength=strength, candidates=len(families),
                          variables=len(lp.default_variable()), queries=len(trace),
                          feasible_queries=sum(bool(answer) for _, _, answer in trace),
                          capture_seconds=seconds, collection_log=str(log_path))


def replay(lp, trace, strategy):
    setup_started = perf_counter()
    if strategy == 'cached_bounds':
        program = SCIPBinaryProgram(lp)
        keys = tuple(program.variables)
        model = program.model
        previous_lower = [program.get_min(key) for key in keys]
        previous_upper = [program.get_max(key) for key in keys]
    else:
        owner, model, variables = copy_binary_model(lp)
        keys = tuple(variables)
        previous_lower = [int(variables[key].getLbOriginal()) for key in keys]
        previous_upper = [int(variables[key].getUbOriginal()) for key in keys]
        if strategy == 'penalty_reopt':
            model.enableReoptimization()
            coefficients = {key: int(hi == 0)-int(lo == 1)
                            for key, lo, hi in zip(keys, previous_lower, previous_upper)
                            if int(hi == 0)-int(lo == 1)}
    fixed_one_count = sum(previous_lower)
    setup_seconds = perf_counter()-setup_started
    solved, nodes, solves = False, 0, 0
    statuses = Counter()
    started = perf_counter()
    for number, (lower, upper, expected) in enumerate(trace):
        if len(lower) != len(keys) or len(upper) != len(keys):
            raise ValueError('query columns do not match the copied model')
        changes = [(key, old_lo, old_hi, lo, hi)
                   for key, old_lo, old_hi, lo, hi in
                   zip(keys, previous_lower, previous_upper, lower, upper)
                   if lo != old_lo or hi != old_hi]
        fixed_one_count += sum(lo-old_lo for _, old_lo, _, lo, _ in changes)
        previous_lower, previous_upper = lower, upper
        if strategy == 'cached_bounds':
            for key, old_lo, old_hi, lo, hi in changes:
                if lo != old_lo:
                    program.set_min(key, lo)
                if hi != old_hi:
                    program.set_max(key, hi)
            actual = program.feasible()
        else:
            if solved:
                if strategy == 'penalty_reopt':
                    model.freeReoptSolve()
                else:
                    model.freeTransform()
            if strategy == 'hard_bound_fresh':
                # Relax before tightening, avoiding transient contradictory
                # intervals when switching the value of a fixed binary.
                for key, old_lo, old_hi, lo, hi in changes:
                    if lo < old_lo:
                        model.chgVarLb(variables[key], lo)
                    if hi > old_hi:
                        model.chgVarUb(variables[key], hi)
                for key, old_lo, old_hi, lo, hi in changes:
                    if lo > old_lo:
                        model.chgVarLb(variables[key], lo)
                    if hi < old_hi:
                        model.chgVarUb(variables[key], hi)
            else:
                for key, _, _, lo, hi in changes:
                    coefficient = int(hi == 0)-int(lo == 1)
                    if coefficient:
                        coefficients[key] = coefficient
                    else:
                        coefficients.pop(key, None)
                model.chgReoptObjective(quicksum(
                    coefficient*variables[key]
                    for key, coefficient in coefficients.items()))
            model.optimize()
            solved = True
            solves += 1
            nodes += model.getNNodes()
            status = str(model.getStatus())
            statuses[status] += 1
            if status == 'infeasible':
                actual = False
            elif status != 'optimal':
                raise RuntimeError('SCIP did not decide the query: '+status)
            else:
                tolerance = model.feastol()
                target = -fixed_one_count
                actual = (True if strategy == 'hard_bound_fresh' else
                          abs(model.getObjVal()-target) <= tolerance)
                if strategy == 'penalty_reopt' and model.getObjVal() < target-tolerance:
                    raise RuntimeError('the penalty objective violated its known lower bound')
                if actual:
                    solution = model.getBestSol()
                    values = [model.getSolVal(solution, variables[key]) for key in keys]
                    if not all(lo-tolerance <= value <= hi+tolerance
                               for lo, value, hi in zip(lower, values, upper)):
                        raise RuntimeError('SCIP returned a witness outside the branch')
        if actual != expected:
            raise AssertionError((strategy, number, actual, expected))
    result = dict(strategy=strategy, queries=len(trace),
                  seconds=perf_counter()-started, setup_seconds=setup_seconds)
    if strategy == 'cached_bounds':
        result['statistics'] = dict(program.statistics)
        result['solves'] = program.statistics.get('solves', 0)
        result['nodes'] = program.statistics.get('nodes', 0)
    else:
        result.update(solves=solves, nodes=nodes, statuses=dict(statuses),
                      reopt_runs=model.getNReoptRuns())
    return result


def smoke():
    """Every bound pattern, including contradictions and repeated relaxation."""
    lp = MixedIntegerLinearProgram(solver='SCIP')
    lp.set_binary(lp.default_variable())
    dimensions = lp.new_variable(integer=True, nonnegative=False)
    x, s, y, t = lp['x'], dimensions['S'], lp['y'], dimensions['T']
    lp.set_min(s, 0)
    lp.set_max(s, 5)
    lp.set_min(t, -1)
    lp.set_max(t, 2)
    lp.add_constraint(s == 3*x+2*y)
    lp.add_constraint(t+s >= 2)
    lp.add_constraint(t-y <= 1)
    lp.add_constraint(x+y <= 1)
    trace = []
    for _ in range(3):
        for lower in itertools.product((0, 1), repeat=2):
            for upper in itertools.product((0, 1), repeat=2):
                expected = any(sum(bits) == 1 and all(lo <= bit <= hi for lo, bit, hi
                               in zip(lower, bits, upper))
                               for bits in itertools.product((0, 1), repeat=2))
                trace.append((lower, upper, expected))
    return [replay(lp, trace, strategy) for strategy in STRATEGIES]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', action='append', choices=['M333', 'det3'])
    parser.add_argument('--strength', action='append', choices=['default', 'one'])
    parser.add_argument('--repeats', type=int, default=2)
    parser.add_argument('--smoke-only', action='store_true')
    parser.add_argument('--output', type=Path, default=Path('/tmp/bapolar-scip-reopt-results.json'))
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error('--repeats must be positive')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    native = pyscipopt.Model()
    report = dict(sage=sage_version, python=sys.version.split()[0],
                  pyscipopt=pyscipopt.__version__,
                  scip=[native.getMajorVersion(), native.getMinorVersion(), native.getTechVersion()],
                  references=REFERENCES, source_sha256=source_hashes(),
                  timing_scope='Replay of identical feasibility queries; common model/chart construction excluded.',
                  smoke=smoke(), workloads=[])
    native.free()

    def save():
        report['source_sha256_after'] = source_hashes()
        report['sources_unchanged'] = report['source_sha256'] == report['source_sha256_after']
        args.output.write_text(json.dumps(report, indent=2)+'\n')

    save()
    if not args.smoke_only:
        from multigraded_gb import _native
        _native()
        log_dir = args.output.parent/(args.output.stem+'-logs')
        log_dir.mkdir(parents=True, exist_ok=True)
        for case in args.case or ['M333']:
            for strength in args.strength or ['default']:
                lp, trace, workload = collect_trace(case, strength, log_dir/(case+'-'+strength+'.log'))
                workload['runs'] = []
                report['workloads'].append(workload)
                for repetition in range(args.repeats):
                    for strategy in STRATEGIES:
                        row = replay(lp, trace, strategy)
                        row['repetition'] = repetition
                        workload['runs'].append(row)
                        print(json.dumps(dict(case=case, strength=strength, **row)), flush=True)
                        save()
    print('All replay and exhaustive smoke answers matched; output:', args.output)


if __name__ == '__main__':
    main()

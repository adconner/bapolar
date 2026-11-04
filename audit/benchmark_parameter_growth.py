"""Controlled cost of growing a chart by one coefficient at each step.

This is an embedding microbenchmark, not an end-to-end apolarity search. It
uses each source's get_ring and liftR on independent monic homogeneous chart
rows, with the old capacity check or the new exact-ring rule. No Groebner,
raising, feasibility, or square calculation is timed. All rings/maps are warmed
before interleaved paired repetitions. Support checks outside the timed region
prove that both representations generate the same polynomial ideal at every
warm-up stage and at the end of every measured repetition.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import statistics
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import QQ, ZZ, PolynomialRing, matrix
from audit.benchmark_parameter_state import load_code, source_hashes


def setup(source, exact, physical, maximum):
    code, namespace = load_code(source)
    if hasattr(code.BorderApolarity, 'num_params') != exact:
        raise ValueError('source has the wrong parameter-state API')
    R = PolynomialRing(QQ, 'x', physical)
    problem = code.BorderApolarity((R.gen(physical-1)**2, (physical,),
                                   matrix(ZZ, 0, physical), []))
    monomials = [m for m in problem.all_monomials((2,), problem.R0)
                 if m != problem.R0.gen(physical-1)**2]
    tail = min(monomials)
    heads = sorted((m for m in monomials if m != tail), reverse=True)[:maximum]
    if len(heads) < maximum:
        raise ValueError('not enough independent quadratic chart heads')
    return problem, namespace['liftR'], heads, tail


def signature(J, physical, parameters):
    rows = []
    for p in J.gens():
        if not p:
            continue
        terms = []
        for exponent, coefficient in p.dict().items():
            exponent = tuple(map(int, exponent))
            if any(exponent[physical+parameters:]):
                raise AssertionError('an unused capacity variable occurs in a generator')
            terms.append((exponent[:physical+parameters], str(coefficient)))
        rows.append(tuple(sorted(terms)))
    return tuple(sorted(rows))


def grow(problem, lift, heads, tail, steps, exact, validate_stages=False):
    J = problem.R0.ideal([])
    metrics = Counter()
    requested, returned = [], []
    snapshots = []
    started = perf_counter()
    for parameters in range(1, steps+1):
        R = J.ring()
        if exact or parameters > R.ngens()-problem.nvars:
            t0 = perf_counter()
            R = problem.get_ring(parameters)
            metrics['get_ring_seconds'] += perf_counter()-t0
            metrics['get_ring_calls'] += 1
            requested.append(parameters)
            returned.append(int(R.ngens()-problem.nvars))
            previous = [p for p in J.gens() if p]
            metrics['existing_generators_embedded'] += len(previous)
            metrics['parent_changes'] += sum(p.parent() is not R for p in previous)
            t0 = perf_counter()
            J = R.ideal([lift(p, R) for p in previous])
            metrics['existing_generator_embedding_seconds'] += perf_counter()-t0
            metrics['ring_expansions'] += 1
        # The head and tail are physical monomials; their lifts occur in both
        # algorithms, as in the actual search's plus_cur generator creation.
        metrics['physical_monomial_lifts'] += 2
        metrics['parent_changes'] += int(heads[parameters-1].parent() is not R)
        metrics['parent_changes'] += int(tail.parent() is not R)
        polynomial = lift(heads[parameters-1], R)+R.gen(problem.nvars+parameters-1)*lift(tail, R)
        J = R.ideal([p for p in J.gens() if p]+[polynomial])
        if validate_stages:
            snapshots.append((J, parameters))
    seconds = perf_counter()-started
    # Canonical coefficient-variable positions replace capacity padding.
    stages = [signature(ideal, problem.nvars, n) for ideal, n in snapshots]
    final = signature(J, problem.nvars, steps)
    metrics['distinct_parameter_ring_arities'] = len(set(returned))
    return dict(seconds=seconds, metrics=dict(metrics), requested_arities=requested,
                returned_arities=returned, parameters=steps,
                physical_parameters=int(J.ring().ngens()-problem.nvars),
                final_signature=final, stage_signatures=stages)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--padded-source', type=Path, required=True)
    parser.add_argument('--exact-source', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--physical', type=int, default=8)
    parser.add_argument('--steps', type=int, action='append')
    parser.add_argument('--repeats', type=int, default=100)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    steps = tuple(dict.fromkeys(args.steps or (16, 32)))
    if args.physical < 2 or args.repeats < 1 or min(steps) < 1:
        parser.error('physical variables, steps, and repetitions must be positive')
    sources = {'padded': args.padded_source.resolve(), 'exact': args.exact_source.resolve()}
    hashes = {label: source_hashes(source) for label, source in sources.items()}
    script = Path(__file__)
    own_hash = hashlib.sha256(script.read_bytes()).hexdigest()
    helper = script.with_name('benchmark_parameter_state.py')
    helper_hash = hashlib.sha256(helper.read_bytes()).hexdigest()
    contexts = {label: setup(source, label == 'exact', args.physical, max(steps))
                for label, source in sources.items()}
    result = dict(sources={label: str(source) for label, source in sources.items()},
                  source_sha256=hashes, benchmark_sha256=own_hash, helper_sha256=helper_hash,
                  physical_variables=args.physical, repeats=args.repeats, step_counts=steps,
                  scope=__doc__, timing_order='Interleaved padded/exact; reversed on odd repetitions.',
                  rings_and_maps_warmed=True, runs=[], summaries=[])
    path = args.output.resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    for count in steps:
        reference = None
        for label, (problem, lift, heads, tail) in contexts.items():
            warm = grow(problem, lift, heads, tail, count, label == 'exact', True)
            if reference is None:
                reference = warm['stage_signatures']
            if warm['stage_signatures'] != reference:
                raise AssertionError('old and new chart generators differ at a growth stage')
        expected = reference[-1]
        for repetition in range(args.repeats):
            order = ('padded', 'exact') if repetition % 2 == 0 else ('exact', 'padded')
            for label in order:
                row = grow(*contexts[label], count, label == 'exact')
                if row.pop('final_signature') != expected:
                    raise AssertionError('measured chart generators changed')
                row.pop('stage_signatures')
                row.update(label=label, steps=count, repetition=repetition)
                result['runs'].append(row)
        summary = dict(steps=count, stage_generators_equal=True,
                       normalized_generator_sha256=hashlib.sha256(repr(expected).encode()).hexdigest())
        for label in ('padded', 'exact'):
            rows = [row for row in result['runs'] if row['steps'] == count and row['label'] == label]
            keys = set().union(*(row['metrics'] for row in rows))
            summary[label] = dict(median_seconds=statistics.median(row['seconds'] for row in rows),
                total_seconds=sum(row['seconds'] for row in rows),
                median_metrics={key: statistics.median(row['metrics'].get(key, 0) for row in rows)
                                for key in sorted(keys)},
                requested_arities=rows[0]['requested_arities'], returned_arities=rows[0]['returned_arities'],
                physical_parameters=rows[0]['physical_parameters'])
        summary['exact_over_padded'] = summary['exact']['median_seconds']/summary['padded']['median_seconds']
        result['summaries'].append(summary)
        print(json.dumps(summary), flush=True)
    result['source_sha256_end'] = {label: source_hashes(source) for label, source in sources.items()}
    result['sources_unchanged'] = result['source_sha256_end'] == hashes
    result['benchmark_unchanged'] = hashlib.sha256(script.read_bytes()).hexdigest() == own_hash
    result['helper_unchanged'] = hashlib.sha256(helper.read_bytes()).hexdigest() == helper_hash
    path.write_text(json.dumps(result, indent=2)+'\n')
    if not all(result[name] for name in ('sources_unchanged', 'benchmark_unchanged', 'helper_unchanged')):
        raise RuntimeError('sources changed during the growth benchmark')
    print('Results:', path, flush=True)


if __name__ == '__main__':
    main()

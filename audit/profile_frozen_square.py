"""Read-only public square-only workload for the saved frozen M224 ideal.

Rank 12 is rejected by its (112) square bound. Rank 11 is only a positive
control for that requested square bound: no ordinary Hilbert-function degrees
are modeled, and its returned ideal is not claimed to be a rank-11 ideal.
"""
import contextlib
import hashlib
import json
from pathlib import Path
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.version import version as sage_version
import pyscipopt
from audit.support import ROOT, load_code
from audit.benchmark_lazy_cuts import search_with_strategy
from multigraded_gb import _native


def source_hashes():
    return {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
            for name in ('bapolar.py', 'bapolar.texw', 'square_cuts.py', 'quiver_ip.py',
                         'lazy_combinatorics.py', 'scip_lazy.py',
                         'multigraded_gb.py', '_multigraded_gb.pyx', 'audit/exact.py',
                         'audit/profile_frozen_square.py', 'audit/M224-degree3-results.json')}


def run():
    hashes = source_hashes()
    code, namespace = load_code()
    _native()  # Compilation is excluded from reported timings.
    problem = code.BorderApolarity(code.matrixmult_ti(2, 2, 4))
    saved = json.loads((ROOT/'audit'/'M224-degree3-results.json').read_text())
    ideal = problem.R0.ideal([problem.R0(p) for p in saved['generators']])
    started = perf_counter()
    core = code.JDat(problem, ideal)
    core_seconds = perf_counter()-started
    original_square = namespace['square']
    square_calls = []

    def traced_square(ba, family, degrees=None):
        started = perf_counter()
        result = original_square(ba, family, degrees)
        square_calls.append(dict(seconds=perf_counter()-started,
            requested_degrees=degrees, input_generators=len(family[0].gens()),
            output_generators=len(result.gens())))
        return result

    namespace['square'] = traced_square
    records = []
    schedule = [('cold_eager', 'eager', 12), ('repeated_eager', 'eager', 12),
                ('hybrid', 'hybrid', 12), ('lazy', 'lazy', 12), ('resolve', 'resolve', 12),
                ('positive_square_only_rank11', 'eager', 11)]
    try:
        for label, strategy, rank in schedule:
            square_calls.clear()
            started = perf_counter()
            with (ROOT/'audit'/('frozen-square-'+label+'.log')).open('w') as log, contextlib.redirect_stdout(log):
                if strategy == 'eager':
                    families = list(problem.get_ideals_for_tm(rank, (), (), mod=core,
                        square_tests=((1, 1, 2),), backend='z3', subspace_budget=0))
                else:
                    families = list(search_with_strategy(problem,rank,(),(),strategy,mod=core,
                        square_tests=((1, 1, 2),), subspace_budget=0))
            seconds = perf_counter()-started
            expected = int(rank == 11)
            if len(families) != expected or any(xi for _, xi in families):
                raise AssertionError('unexpected public square-only outcome')
            record = dict(label=label, strategy=strategy, rank_for_square_bound=rank,
                seconds=seconds, candidates=len(families), expected_candidates=expected,
                feasibility_backend='Z3 exact Boolean' if strategy == 'eager' else 'SCIP',
                square_calls=list(square_calls),
                core_square_cache=core.get_core_square.cache_info()._asdict())
            records.append(record)
            print(json.dumps(record), flush=True)
    finally:
        namespace['square'] = original_square
    if sum(len(record['square_calls']) for record in records) != 1:
        raise AssertionError('fixed K^2 was recomputed after its first cached construction')
    if source_hashes() != hashes:
        raise RuntimeError('source files changed during profiling; rerun against a stable snapshot')
    return dict(sage=sage_version, pyscipopt=pyscipopt.__version__, source_sha256=hashes,
        tensor='M224', tensor_factor_dimensions=[4, 8, 8], square_tests=[[1, 1, 2]],
        ordinary_searched_degrees=[], ordinary_checked_degrees=[], subspace_budget=0,
        scope='Requested (112) square bound only; rank11 control does not assert the ordinary rank11 Hilbert function.',
        native_compilation_included=False, core_construction_seconds=core_seconds,
        canonical_core_generators=len(core.J.gens()), runs=records)


if __name__ == '__main__':
    result = run()
    (ROOT/'audit'/'frozen-square-results.json').write_text(json.dumps(result, indent=2)+'\n')

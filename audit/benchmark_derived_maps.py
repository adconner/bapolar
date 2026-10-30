"""Fresh end-to-end comparison of bounded exact derived-arrow supplements."""
import argparse
import contextlib
import hashlib
import json
from pathlib import Path
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from audit.benchmark_lazy_cuts import code, problem_case, signatures, search_with_strategy
from audit.derived_maps import derive_maps, supplement_stars, add_eager_supplements
import lazy_combinatorics


def run(case, strategy, selection, cap, node_limit):
    start = perf_counter()
    problem, rank, searched, checked, core = problem_case(case)
    data = core or problem.zero
    statistics = {}
    maps, stars = (), ()
    if selection != 'none':
        Q = data.get_quiver_representation(searched, checked)
        maps, statistics['maps'] = derive_maps(Q, selection=selection, max_new=cap)
        stars = supplement_stars(data, Q, maps, node_limit=node_limit)
    original = lazy_combinatorics.FlagCutOracle

    class SupplementedOracle(original):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.stars = tuple(sorted(self.stars+stars, key=lambda s: s.nrows*s.ncols))
            self.keys = tuple(dict.fromkeys(key for s in self.stars for key in s.column_keys+s.row_keys))
            self.statistics['flag_stars'] = len(self.stars)

    def modify(lp):
        if strategy in ('eager', 'hybrid'):
            statistics['supplement_cuts'] = add_eager_supplements(
                lp, stars, code.get_flag_inequalities2,
                relation_bound=4 if strategy == 'eager' else 1)

    lazy_combinatorics.FlagCutOracle = SupplementedOracle
    try:
        path = Path(__file__).with_name('derived-%s-%s-%s.log' % (case, strategy, selection))
        with path.open('w') as log, contextlib.redirect_stdout(log):
            families = list(search_with_strategy(
                problem, rank, searched, checked, strategy, mod=core,
                cut_node_limit=node_limit, cut_statistics=statistics, modify_lp=modify))
            signature = signatures(problem, families, searched)
    finally:
        lazy_combinatorics.FlagCutOracle = original
    result = dict(case=case, strategy=strategy, selection=selection, cap=cap,
                  seconds=perf_counter()-start, candidates=len(families),
                  signature_sha256=hashlib.sha256(repr(signature).encode()).hexdigest(),
                  statistics=statistics)
    print(json.dumps(result), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', action='append', default=[])
    parser.add_argument('--strategy', action='append', default=[])
    parser.add_argument('--selection', action='append', default=[])
    parser.add_argument('--cap', type=int, default=64)
    parser.add_argument('--node-limit', type=int, default=32)
    parser.add_argument('--output', default='audit/derived-results.json')
    args = parser.parse_args()
    from multigraded_gb import _native
    _native()
    results = []
    for case in args.case or ['M333', 'det3', 'core_bad', 'core_positive']:
        reference = None
        for strategy in args.strategy or ['eager', 'hybrid']:
            for selection in args.selection or ['none', 'cancellation']:
                result = run(case, strategy, selection, args.cap, args.node_limit)
                reference = reference or result['signature_sha256']
                if result['signature_sha256'] != reference:
                    raise AssertionError('derived maps changed the actual subspaces')
                results.append(result)
                Path(args.output).write_text(json.dumps(results, indent=2)+'\n')

"""Compare padded tuple states and exact ideal-only parameter states.

Run each source tree in its own process with the same Nix development shell::

    sage -python audit/benchmark_parameter_state.py --source /tmp/baseline \
        --label padded --output /tmp/parameter-state-padded.json

The paper cases compare canonical QQ ideal components. Small parameterized
cases compare every GF(3) specialization, including zero parameters and all
parameter equations, independently of coefficient-variable names. These finite
fiber comparisons are regression evidence, not a claim about all field points.
"""
import argparse
from collections import Counter, defaultdict
import contextlib
import hashlib
import inspect
from itertools import product
import json
from pathlib import Path
import platform
import sys
from time import perf_counter
from types import SimpleNamespace
from unittest.mock import patch

from sage.all import GF, QQ, ZZ, PolynomialRing, block_matrix, matrix
from sage.version import version as sage_version
import sage.all
from sage.libs.singular.function_factory import ff
import pyscipopt


WORKSPACE = Path(__file__).resolve().parents[1]
LOAD_FILES = ('bapolar.py', 'misc.py', 'symmetry.py', 'hyperplane.py',
              'tensors.py', 'quiver_ip.py', 'koszul.py')
SOURCE_FILES = LOAD_FILES + (
    'scip_incremental.py', 'scip_lazy.py', 'z3_backend.py',
    'lazy_combinatorics.py', 'lazy_flag_cuts.py', 'square_cuts.py',
    'subspace_cuts.py', 'quiver_maps.py', 'multigraded_gb.py',
    '_multigraded_gb.pyx')
CASES = ('M333', 'det3', 'nonmonomial_square', 'shared_prefix')


def source_hashes(source):
    return {name: hashlib.sha256((source/name).read_bytes()).hexdigest()
            for name in SOURCE_FILES}


def load_code(source):
    import math
    sys.path.insert(0, str(source))
    namespace = dict(vars(sage.all), ff=ff, math=math, sys=sys)
    for name in LOAD_FILES:
        path = source/name
        exec(compile(path.read_text(), str(path), 'exec'), namespace)
    return SimpleNamespace(**namespace), namespace


def unpack(problem, family, exact):
    return (family, int(problem.num_params(family))) if exact else family


def state(problem, ideal, parameters, exact):
    return ideal if exact else (ideal, parameters)


def initial_keyword(ideal, parameters, exact):
    return {'J': ideal} if exact else {'Jxi': (ideal, parameters)}


def build_paper(code, name):
    if name == 'M333':
        info = code.matrixmult_ti(3, 3, 3)
    else:
        tensor, dims, weights, raising = code.det(3)
        tensor, dims = code.tensor_polarize((tensor, dims))
        info = (tensor, dims, block_matrix([[weights]*3]),
                [sage.all.block_diagonal_matrix([x]*3) for x in raising])
    return code.BorderApolarity(info)


def execute(code, case, backend, exact):
    if case in ('M333', 'det3'):
        problem = build_paper(code, case)
        families = list(problem.get_ideals_for_tm(
            16, ((1, 1, 0),), ((2, 1, 0), (1, 2, 0)), backend=backend))
        return problem, families, 8 if case == 'M333' else 4

    if case == 'nonmonomial_square':
        R = PolynomialRing(QQ, 'x', 6)
        problem = code.BorderApolarity((R.gen(5)**2, (6,), matrix(ZZ, 0, 6), []))
        a, b, c, d, e, f = problem.R0.gens()
        core = code.JDat(problem, problem.R0.ideal(b+c))
        # Lines in a four-dimensional quotient give four affine charts and
        # 40 points of P^3(F_3), with up to three coefficient parameters.
        families = list(problem.get_ideals_for_tm(
            4, ((1,),), ((2,),), mod=core, square_tests=((2,),), backend=backend))
        return problem, families, None

    R = PolynomialRing(QQ, 'x', 7)
    problem = code.BorderApolarity((R.gen(6)**2, (7,), matrix(ZZ, 0, 7), []))
    R = problem.get_ring(2)
    a, b, c, d, e, f, g = R.gens()[:7]
    t, u = R.gens()[7:9]
    # Both branches share t. Their second parameters are independent and
    # must become two distinct variables when the branches are joined.
    first = R.ideal(b+t*c, a+u*d)
    second = R.ideal(b+t*c, e+u*f)
    inputs = [state(problem, J, 2, exact) for J in (first, second)]
    joined = problem.sum_ideals(inputs, **({'common_params': 1} if exact else {'xi_common': 1}))
    J, parameters = unpack(problem, joined, exact)
    simplified = problem.quick_simplify(
        (J, [J.ring().one()]) if exact else (J, [J.ring().one()], parameters), starti=1)
    J = simplified[0]
    parameters = int(problem.num_params(J)) if exact else simplified[2]
    # A finite staged search extends this existing three-parameter state.
    # Its check-only degree does not assert a full point-ideal Hilbert series.
    families = list(code.search_by_sequence(
        problem, 4, [[(1,)]], mode=('individual', 1), backend=backend,
        **initial_keyword(J, parameters, exact)))
    return problem, families, None


def measured_adapter(base, records, metrics):
    index = tuple(inspect.signature(base.__init__).parameters).index('statistics')-1

    class Measured(base):
        def __init__(self, *args, **kwargs):
            metrics['models'] += 1
            lp = args[0] if args else kwargs['lp']
            metrics['variables'] += lp.get_backend().ncols()
            metrics['constraints'] += lp.get_backend().nrows()
            if len(args) > index:
                args = list(args)
                record = args[index]
                if record is None:
                    record = args[index] = {}
            else:
                record = kwargs.get('statistics')
                if record is None:
                    record = {}
                kwargs['statistics'] = record
            records.append(record)
            super().__init__(*args, **kwargs)
    return Measured


@contextlib.contextmanager
def instrumentation(code, namespace, metrics, records):
    import scip_lazy
    get_ring = code.BorderApolarity.get_ring
    lift = namespace['liftR']
    requested, returned = Counter(), Counter()
    ring_ids = set()

    def ring(problem, params=0):
        start = perf_counter()
        result = get_ring(problem, params)
        metrics['get_ring_seconds'] += perf_counter()-start
        metrics['get_ring_calls'] += 1
        requested[int(params)] += 1
        returned[int(result.ngens()-problem.nvars)] += 1
        ring_ids.add(id(result))
        return result

    def coercion(polynomial, target):
        start = perf_counter()
        answer = lift(polynomial, target)
        metrics['liftR_seconds'] += perf_counter()-start
        metrics['liftR_calls'] += 1
        metrics['liftR_parent_changes'] += int(polynomial.parent() is not target)
        return answer

    eager = measured_adapter(code.BinaryProgram, records, metrics)
    lazy = measured_adapter(scip_lazy.LazyBinaryProgram, records, metrics)
    with patch.object(code.BorderApolarity, 'get_ring', ring), \
            patch.dict(namespace, BinaryProgram=eager, liftR=coercion), \
            patch.object(scip_lazy, 'LazyBinaryProgram', lazy):
        yield
    metrics['requested_parameter_arities'] = dict(requested)
    metrics['returned_parameter_arities'] = dict(returned)
    metrics['distinct_ring_objects'] = len(ring_ids)


def component_signature(problem, ideal, degree, field):
    R = ideal.ring()
    monomials = list(problem.all_monomials(degree, R))
    rows = []
    for polynomial in ideal.gens():
        if not polynomial:
            continue
        difference = tuple(a-b for a, b in zip(degree, problem.polynomial_tm(polynomial)))
        if min(difference) < 0:
            continue
        for multiplier in problem.all_monomials(difference, R):
            q = polynomial*multiplier
            rows.append([q.monomial_coefficient(m) for m in monomials])
    basis = matrix(field, len(rows), len(monomials), rows).row_space().basis_matrix()
    return tuple(tuple(str(value) for value in row) for row in basis)


def signatures(problem, families, exact):
    states = [unpack(problem, family, exact) for family in families]
    finite = any(parameters for _, parameters in states)
    field = GF(3) if finite else QQ
    R = PolynomialRing(field, problem.R0.variable_names(), order='degrevlex')
    degrees = sorted({problem.polynomial_tm(p) for J, _ in states for p in J.gens()
                      if p and not problem.lm(p).is_constant()})
    answer, valid = set(), 0
    for ideal, parameters in states:
        for values in product(range(3), repeat=parameters) if finite else [()]:
            image = R.gens()+tuple(field(value) for value in values)
            image += (R.zero(),)*(ideal.ring().ngens()-len(image))
            if finite:
                # Reduction QQ -> F_3 is defined here coefficient by
                # coefficient (all denominators must be invertible), not as
                # a nonexistent unital homomorphism of the coefficient fields.
                generators = [R.sum(field(coefficient)*R.prod(image[i]**power
                    for i, power in exponent.sparse_iter())
                    for exponent, coefficient in polynomial.dict().items())
                    for polynomial in ideal.gens()]
            else:
                substitution = ideal.ring().hom(image, R)
                generators = [substitution(p) for p in ideal.gens()]
            if any(p and p.is_constant() for p in generators):
                continue
            valid += 1
            specialized = R.ideal(generators)
            answer.add(tuple((degree, component_signature(problem, specialized, degree, field))
                             for degree in degrees))
    return dict(field=str(field), degrees=degrees, valid_assignments=valid,
                distinct_ideals=len(answer),
                sha256=hashlib.sha256(repr(sorted(answer)).encode()).hexdigest())


def run(code, namespace, case, backend, repetition, exact, directory):
    metrics, records = defaultdict(float), []
    log = directory/('%s-%s-%d.log' % (case, backend, repetition))
    with log.open('w') as stream, contextlib.redirect_stdout(stream):
        with instrumentation(code, namespace, metrics, records):
            start = perf_counter()
            problem, families, expected = execute(code, case, backend, exact)
            seconds = perf_counter()-start
        if expected is not None and len(families) != expected:
            raise AssertionError('paper candidate count changed')
        start = perf_counter()
        signature = signatures(problem, families, exact)
        signature_seconds = perf_counter()-start
    if case == 'nonmonomial_square' and signature['distinct_ideals'] != 40:
        raise AssertionError('expected all 40 points of P^3(F_3)')
    if case == 'shared_prefix' and signature['distinct_ideals'] != 27:
        raise AssertionError('shared-prefix parameters were identified or lost')
    states = [unpack(problem, family, exact) for family in families]
    counters = defaultdict(float)
    for record in records:
        for key, value in record.items():
            if isinstance(value, (int, float)):
                counters[key] += value
    row = dict(case=case, backend=backend, repetition=repetition, seconds=seconds,
               signature_seconds=signature_seconds, signature=signature,
               families=len(families), metrics=dict(metrics), counters=dict(counters),
               parameter_histogram=dict(Counter(int(n) for _, n in states)),
               output_states=[dict(parameters=int(n), physical_parameters=int(J.ring().ngens()-problem.nvars),
                                   unused_capacity=int(J.ring().ngens()-problem.nvars-n))
                              for J, n in states], log=str(log))
    print(json.dumps(row), flush=True)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=WORKSPACE)
    parser.add_argument('--label', choices=('padded', 'exact'), required=True)
    parser.add_argument('--case', action='append', choices=CASES)
    parser.add_argument('--backend', action='append', choices=('scip_eager', 'scip_lazy'))
    parser.add_argument('--repeats', type=int, default=2)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error('repeats must be positive')
    source = args.source.resolve()
    path = args.output.resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    directory = path.parent/(path.stem+'-logs')
    directory.mkdir(exist_ok=True)
    hashes = source_hashes(source)
    own_hash = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    code, namespace = load_code(source)
    exact = hasattr(code.BorderApolarity, 'num_params')
    if exact != (args.label == 'exact'):
        raise RuntimeError('source API and requested label disagree')
    from multigraded_gb import _native
    _native()
    with open('/dev/null', 'w') as sink, contextlib.redirect_stdout(sink):
        problem = code.BorderApolarity(code.matrixmult_ti(2, 2, 2))
        list(problem.get_ideals_for_tm(6, ((1, 1, 0),), ((2, 1, 0), (1, 2, 0))))
    cases = args.case or CASES
    backends = args.backend or ('scip_eager', 'scip_lazy')
    result = dict(label=args.label, source=str(source), sage=sage_version,
                  python=platform.python_version(), pyscipopt=pyscipopt.__version__,
                  repeats=args.repeats, cases=cases, backends=backends,
                  source_sha256=hashes, benchmark_sha256=own_hash, runs=[],
                  timing_scope='Fresh setup and search; native compilation warmed; signatures excluded.',
                  ring_metric_scope='get_ring calls/returns, not physical allocator events; Sage can intern rings.',
                  signature_scope='QQ canonical generating components, or every GF(3) fiber for parameterized cases.')
    for case in cases:
        reference = None
        for repetition in range(args.repeats):
            for backend in backends:
                row = run(code, namespace, case, backend, repetition, exact, directory)
                result['runs'].append(row)
                path.write_text(json.dumps(result, indent=2)+'\n')
                if reference is None:
                    reference = row['signature']['sha256']
                if row['signature']['sha256'] != reference:
                    raise AssertionError('backend or repetition changed actual ideal fibers')
    result['source_sha256_end'] = source_hashes(source)
    result['sources_unchanged'] = hashes == result['source_sha256_end']
    result['benchmark_unchanged'] = own_hash == hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    path.write_text(json.dumps(result, indent=2)+'\n')
    if not result['sources_unchanged'] or not result['benchmark_unchanged']:
        raise RuntimeError('source or benchmark changed during timing')
    print('Results:', path, flush=True)


if __name__ == '__main__':
    main()

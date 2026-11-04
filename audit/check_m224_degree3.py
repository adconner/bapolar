"""Construct and independently verify an M224 apolar ideal through degree 3.

Run with Sage's Python; --verify-only checks the saved exact generators without
running any ideal or pivot search.  The assertion concerns the multigraded
Hilbert function in total degrees <=3, not smoothability or border rank <=12.
"""
import argparse
from collections import defaultdict
import contextlib
import hashlib
import json
from pathlib import Path
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import QQ, matrix, vector
from audit.check_m224 import code, namespace, ROOT
from audit.exact import ExactBinaryProgram

namespace['BinaryProgram'] = ExactBinaryProgram
ARTIFACT = ROOT/'audit'/'M224-degree3-results.json'


def degrees(total):
    return [(a, b, total-a-b) for a in range(total+1) for b in range(total-a+1)]


class Component:
    def __init__(self, problem, degree):
        self.problem, self.degree = problem, tuple(degree)
        self.monomials = tuple(problem.all_monomials(self.degree))
        self.index = {tuple(m.exponents()[0]): i for i, m in enumerate(self.monomials)}
        self.size = len(self.monomials)

    def coordinates(self, polynomial):
        answer = vector(QQ, self.size)
        for exponent, coefficient in polynomial.dict().items():
            answer[self.index[tuple(exponent)]] += coefficient
        return answer

    def polynomial(self, coordinates):
        return self.problem.R0.sum(c*m for c, m in zip(coordinates, self.monomials))

    def span(self, polynomials):
        rows = [self.coordinates(p) for p in polynomials if p]
        return matrix(QQ, len(rows), self.size, rows).row_space().basis_matrix()

    def raising_matrices(self):
        result = []
        for x in self.problem.Bxs:
            entries = defaultdict(lambda: QQ.zero())
            for j, m in enumerate(self.monomials):
                exponent = m.exponents()[0]
                for (target, source), coefficient in x.dict().items():
                    if exponent[source]:
                        changed = list(exponent)
                        changed[source] -= 1
                        changed[target] += 1
                        entries[j, self.index[tuple(changed)]] += exponent[source]*coefficient
            result.append(matrix(QQ, self.size, self.size, dict(entries), sparse=True))
        return result


def normal_form(row, basis):
    return row-vector(QQ, [row[i] for i in basis.pivots()])*basis


def pad_cubics(component, forced, target):
    """Extend by explicit highest-weight lines in the current quotient."""
    basis = component.span(forced)
    if basis.nrows() > target:
        raise ValueError('forced cubic products already exceed the target dimension')
    actions, added = component.raising_matrices(), []
    while basis.nrows() < target:
        weights = defaultdict(list)
        pivots = set(basis.pivots())
        for i, m in enumerate(component.monomials):
            if i not in pivots:
                weights[component.problem.polynomial_weight(m)].append(i)
        chosen = None
        for weight, indices in sorted(weights.items(), reverse=True):
            entries = {}
            for j, i in enumerate(indices):
                for k, action in enumerate(actions):
                    residual = normal_form(vector(QQ, action.row(i)), basis)
                    for row, coefficient in residual.dict().items():
                        entries[k*component.size+row, j] = coefficient
            equations = matrix(QQ, len(actions)*component.size, len(indices), entries)
            kernel = equations.right_kernel_matrix()
            if kernel.nrows():
                chosen = component.problem.R0.sum(
                    c*component.monomials[i] for i, c in zip(indices, kernel.row(0)))
                break
        if chosen is None:
            raise RuntimeError('no highest-weight line in a nonzero Borel quotient')
        added.append(chosen)
        basis = component.span([component.polynomial(row) for row in basis]+[chosen])
    return added


def mixed_core(problem):
    baseline = json.loads((ROOT/'audit'/'M224-results.json').read_text())
    witness = next(w for w in baseline['111']['point_triples_surviving_over_QQ']
                   if w['quotient_dimension_QQ'] == 12)
    generators = []
    for label, index in [('AB', witness['ab_index']), ('AC', witness['ac_index']),
                         ('BC', baseline['pairs']['BC']['point_candidate_indices'][witness['bc_point_index']])]:
        generators.extend(problem.R0(p) for p in baseline['pairs'][label]['families'][index]['generators']
                          if sum(problem.polynomial_tm(problem.R0(p))) == 2)
    return generators, witness


def construct(problem):
    generators, witness = mixed_core(problem)
    core = code.JDat(problem, problem.R0.ideal(generators))
    search_statistics = []
    for label, degree, checked in [
            ('B', (0, 2, 0), ((0, 3, 0), (1, 2, 0), (0, 2, 1))),
            ('C', (0, 0, 2), ((0, 0, 3), (1, 0, 2), (0, 1, 2)))]:
        start = perf_counter()
        before = ExactBinaryProgram.checks, ExactBinaryProgram.unsat_checks
        seen, selected = 0, None
        with (ROOT/'audit'/('M224-degree3-pure'+label+'.log')).open('w') as log, contextlib.redirect_stdout(log):
            for candidate in problem.get_ideals_for_tm(
                    12, (degree,), checked, mod=core, subspace_budget=0):
                seen += 1
                if problem.num_params(candidate) == 0:
                    selected = candidate
                    break
        if selected is None:
            raise RuntimeError('no parameter-free pure quadratic completion found')
        extra = [p for p in selected.gens() if p and problem.polynomial_tm(p) == degree]
        component = Component(problem, degree)
        generators.extend(component.polynomial(row) for row in component.span(extra))
        search_statistics.append(dict(factor=label, candidate_families_seen=seen,
            seconds=perf_counter()-start, feasibility_checks=ExactBinaryProgram.checks-before[0],
            infeasibility_checks=ExactBinaryProgram.unsat_checks-before[1]))
    # Pure A quadratics vanish because dim Sym^2(A)=10<12.  All three pure
    # cubic components and the mixed cubic components may need new generators.
    cubic_padding = []
    for degree in degrees(3):
        component = Component(problem, degree)
        forced = []
        for p in generators:
            pd = problem.polynomial_tm(p)
            for block in range(3):
                if tuple(pd[i]+int(i == block) for i in range(3)) != degree:
                    continue
                forced.extend(p*x for x in problem.R0.gens()[problem.vixs[block]:problem.vixs[block+1]])
        target = max(0, component.size-12)
        added = pad_cubics(component, forced, target)
        cubic_padding.extend(added)
        print('Cubic', degree, 'forced', component.span(forced).nrows(),
              'added', len(added), 'target', target, flush=True)
    return generators+cubic_padding, dict(mixed_witness=witness, searches=search_statistics,
                                          cubic_generators_added=len(cubic_padding))


def verify(problem, generators):
    """Exact degree-component linear algebra; no GB/search code is called."""
    components = {degree: Component(problem, degree)
                  for total in range(4) for degree in degrees(total)}
    by_degree = defaultdict(list)
    for p in generators:
        if not p:
            continue
        ds = {problem.polynomial_tm(m) for m in p.monomials()}
        ws = {problem.polynomial_weight(m) for m in p.monomials()}
        if len(ds) != 1 or len(ws) != 1:
            raise AssertionError('a generator is not multigraded and weight homogeneous')
        degree = ds.pop()
        if sum(degree) not in (2, 3):
            raise AssertionError('unexpected generator degree')
        contraction = problem.T.parent().zero()
        for exponent, coefficient in p.dict().items():
            term = problem.T
            for i, power in exponent.sparse_iter():
                for _ in range(power):
                    term = term.derivative(term.parent().gen(i))
            contraction += coefficient*term
        if contraction:
            raise AssertionError('a generator does not annihilate the tensor')
        by_degree[degree].append(p)
    spaces, table = {}, []
    for total in range(4):
        for degree in degrees(total):
            component = components[degree]
            rows = list(by_degree[degree])
            for block in range(3):
                if degree[block] == 0:
                    continue
                lower = tuple(degree[i]-int(i == block) for i in range(3))
                for row in spaces[lower]:
                    p = components[lower].polynomial(row)
                    rows.extend(p*x for x in problem.R0.gens()[problem.vixs[block]:problem.vixs[block+1]])
            basis = component.span(rows)
            spaces[degree] = basis
            quotient_dimension = component.size-basis.nrows()
            if quotient_dimension != min(12, component.size):
                raise AssertionError('wrong Hilbert function in '+repr(degree))
            table.append(dict(degree=degree, ambient_dimension=component.size,
                              ideal_dimension=basis.nrows(), quotient_dimension=quotient_dimension))
    raising_checks, multiplication_checks = 0, 0
    # Check literal polynomial derivatives, independently of the exponent-based
    # action matrices used to find highest-weight padding.
    for degree, polynomials in by_degree.items():
        component, basis = components[degree], spaces[degree]
        for p in polynomials:
            for x in problem.Bxs:
                if normal_form(component.coordinates(problem.raise_polynomial(p, x)), basis):
                    raise AssertionError('raising closure fails')
                raising_checks += 1
    for degree, basis in spaces.items():
        if sum(degree) >= 3:
            continue
        for block in range(3):
            target = tuple(degree[i]+int(i == block) for i in range(3))
            for row in basis:
                p = components[degree].polynomial(row)
                for x in problem.R0.gens()[problem.vixs[block]:problem.vixs[block+1]]:
                    if normal_form(components[target].coordinates(p*x), spaces[target]):
                        raise AssertionError('multiplication closure fails')
                    multiplication_checks += 1
    return dict(hilbert_function=table, apolar_generators_checked=len(generators),
                raising_checks=raising_checks, multiplication_checks=multiplication_checks,
                all_degree_components_checked=len(table))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify-only', action='store_true')
    args = parser.parse_args()
    start = perf_counter()
    problem = code.BorderApolarity(code.matrixmult_ti(2, 2, 4))
    if args.verify_only:
        result = json.loads(ARTIFACT.read_text())
        generators = [problem.R0(p) for p in result['generators']]
    else:
        generators, construction = construct(problem)
        result = dict(tensor='M224', rank=12, total_degree_bound=3,
            tensor_factor_dimensions=list(map(int, problem.dims)),
            ring_variables=list(map(str, problem.R0.gens())),
            generators=list(map(str, generators)), construction=construction,
            source_sha256={name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                           for name in ('bapolar.py', 'tensors.py', 'quiver_ip.py',
                                        'audit/exact.py', 'audit/check_m224_degree3.py')})
    result['verification'] = verify(problem, generators)
    result['seconds'] = perf_counter()-start
    if not args.verify_only:
        ARTIFACT.write_text(json.dumps(result, indent=2)+'\n')
        export = ROOT/'audit'/'M224-degree3-ideal.py'
        export.write_text('from sage.all import QQ, PolynomialRing\n\n'+
            'R = PolynomialRing(QQ, names='+repr(tuple(result['ring_variables']))+')\n'+
            'generator_strings = [\n'+''.join('    '+repr(p)+',\n' for p in result['generators'])+
            ']\nJ = R.ideal([R(p) for p in generator_strings])\n')
    print(json.dumps({k: v for k, v in result.items() if k not in
                      ('generators', 'source_sha256', 'verification')}), flush=True)
    print(json.dumps(result['verification']), flush=True)

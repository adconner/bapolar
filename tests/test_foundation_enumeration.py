"""Exhaustive finite-field references for the weak search, without square tests.

The reference enumerates every weight-graded subspace of independently formed
catalecticant kernels. It uses ambient coefficient matrices for containment,
raising, products, and component dimensions; no search, quotient bases, posets,
or Groebner bases enter the reference enumeration.
"""
import contextlib
import io
import itertools
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import *
from audit.support import load_code

code, namespace = load_code()


class FiniteWeakReference:
    def __init__(self, problem, rank, searched, checks, core):
        self.problem = problem
        self.F = problem.F
        self.R = PolynomialRing(self.F, problem.R0.variable_names())
        self.dims = tuple(problem.dims)
        self.rank = rank
        self.searched = tuple(searched)
        self.checks = tuple(checks)
        self.core = [self.R(p) for p in core if p]
        self.monomials = {}

    def degree(self, p):
        degrees = set()
        for exponent in p.exponents():
            offset = 0
            degree = []
            for size in self.dims:
                degree.append(sum(exponent[offset:offset+size]))
                offset += size
            degrees.add(tuple(degree))
        if len(degrees) != 1:
            raise AssertionError('the oracle requires homogeneous generators')
        return degrees.pop()

    def basis_monomials(self, degree):
        if degree not in self.monomials:
            blocks = [list(IntegerVectors(d, size)) for d, size in zip(degree, self.dims)]
            self.monomials[degree] = tuple(
                self.R.prod(y**e for y, e in zip(self.R.gens(), sum((tuple(v) for v in vectors), ())))
                for vectors in itertools.product(*blocks))
        return self.monomials[degree]

    def coefficients(self, p, degree):
        return vector(self.F, [p.monomial_coefficient(m) for m in self.basis_monomials(degree)])

    def polynomial(self, row, degree):
        return self.R.sum(c*m for c, m in zip(row, self.basis_monomials(degree)))

    def component(self, generators, degree):
        rows = []
        for p in generators:
            if not p:
                continue
            difference = tuple(a-b for a, b in zip(degree, self.degree(p)))
            if min(difference) < 0:
                continue
            rows.extend(self.coefficients(p*m, degree) for m in self.basis_monomials(difference))
        return matrix(self.F, len(rows), len(self.basis_monomials(degree)), rows).row_space()

    def raising(self, p, operator):
        return self.R.sum(coefficient*self.R.gen(i)*p.derivative(self.R.gen(j))
                          for (i, j), coefficient in operator.dict().items())

    def annihilator_by_weight(self, degree):
        monomials = self.basis_monomials(degree)
        derivatives = []
        for monomial in monomials:
            p = self.problem.T
            for i, exponent in enumerate(monomial.exponents()[0]):
                for _ in range(exponent):
                    p = p.derivative(p.parent().gen(i))
            derivatives.append(p)
        output_monomials = sorted(set(exponent for p in derivatives for exponent in p.dict()))
        catalecticant = matrix(self.F, len(output_monomials), len(monomials),
                               lambda i, j: derivatives[j].dict().get(output_monomials[i], 0))
        groups = {}
        for i, monomial in enumerate(monomials):
            exponent = monomial.exponents()[0]
            weight = tuple(sum(exponent[j]*self.problem.vwts[k, j] for j in range(self.problem.nvars))
                           for k in range(self.problem.vwts.nrows()))
            groups.setdefault(weight, []).append(i)
        result = []
        for weight, indices in sorted(groups.items()):
            kernel = catalecticant.matrix_from_columns(indices).right_kernel_matrix()
            rows = []
            for row in kernel:
                embedded = vector(self.F, len(monomials))
                for i, value in zip(indices, row):
                    embedded[i] = value
                rows.append(embedded)
            space = matrix(self.F, len(rows), len(monomials), rows).row_space()
            result.append((indices, space))
        return result

    def possible_components(self, degree):
        n = len(self.basis_monomials(degree))
        required = n-min(n, self.rank)
        core = self.component(self.core, degree)
        blocks = self.annihilator_by_weight(degree)
        choices = []
        for indices, ambient in blocks:
            core_rows = []
            for row in core.basis():
                projected = vector(self.F, n)
                for i in indices:
                    projected[i] = row[i]
                core_rows.append(projected)
            frozen = matrix(self.F, len(core_rows), n, core_rows).row_space()
            if not frozen.is_subspace(ambient):
                raise AssertionError('the frozen core is not apolar')
            by_dimension = {}
            for dimension in range(frozen.dimension(), min(required, ambient.dimension())+1):
                candidates = []
                for coordinates in VectorSpace(self.F, ambient.dimension()).subspaces(dimension):
                    subspace = (coordinates.basis_matrix()*ambient.basis_matrix()).row_space()
                    if frozen.is_subspace(subspace):
                        candidates.append(subspace)
                by_dimension[dimension] = candidates
            choices.append(by_dimension)
        for dimensions in itertools.product(*(tuple(block) for block in choices)):
            if sum(dimensions) != required:
                continue
            for summands in itertools.product(*(block[d] for block, d in zip(choices, dimensions))):
                rows = [row for summand in summands for row in summand.basis()]
                space = matrix(self.F, len(rows), n, rows).row_space()
                if all(self.coefficients(self.raising(self.polynomial(row, degree), operator), degree) in space
                       for row in space.basis() for operator in self.problem.Bxs):
                    yield space

    @staticmethod
    def space_key(space):
        return tuple(tuple(row) for row in space.basis_matrix())

    def enumerate(self):
        result = set()
        possibilities = [list(self.possible_components(degree)) for degree in self.searched]
        for spaces in itertools.product(*possibilities):
            generators = self.core+[
                self.polynomial(row, degree)
                for degree, space in zip(self.searched, spaces) for row in space.basis()]
            if any(self.component(generators, degree).dimension() != space.dimension()
                   for degree, space in zip(self.searched, spaces)):
                continue
            if any(self.component(generators, degree).dimension() >
                   len(self.basis_monomials(degree))-min(len(self.basis_monomials(degree)), self.rank)
                   for degree in self.checks):
                continue
            result.add(tuple(self.space_key(space) for space in spaces))
        return result

    def specialize_search(self, families):
        result = set()
        zero_fibers = 0
        for J, xi in families:
            for parameters in itertools.product(self.F, repeat=xi):
                images = (self.R.gens()+tuple(self.R(c) for c in parameters)+
                          (self.R.zero(),)*(J.ring().ngens()-self.problem.nvars-xi))
                specialize = J.ring().hom(images, self.R)
                generators = [specialize(p) for p in J.gens()]
                if any(p and p.is_constant() for p in generators):
                    continue
                spaces = [self.component(generators, degree) for degree in self.searched]
                for degree, space in zip(self.searched, spaces):
                    n = len(self.basis_monomials(degree))
                    if space.dimension() != n-min(n, self.rank):
                        raise AssertionError('a produced fiber has the wrong searched component dimension')
                for degree in self.checks:
                    n = len(self.basis_monomials(degree))
                    if self.component(generators, degree).dimension() > n-min(n, self.rank):
                        raise AssertionError('a produced fiber violates a multiplication bound')
                for p in self.core:
                    degree = self.degree(p)
                    if self.coefficients(p, degree) not in self.component(generators, degree):
                        raise AssertionError('a produced fiber omits the frozen core')
                for p in generators:
                    if not p:
                        continue
                    degree = self.degree(p)
                    component = self.component(generators, degree)
                    if any(self.coefficients(self.raising(p, operator), degree) not in component
                           for operator in self.problem.Bxs):
                        raise AssertionError('a produced fiber is not fixed by raising')
                result.add(tuple(self.space_key(space) for space in spaces))
                if xi and not any(parameters):
                    zero_fibers += 1
        return result, zero_fibers


class FoundationEnumerationTests(unittest.TestCase):
    def setUp(self):
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()

    def tearDown(self):
        self.output.__exit__(None, None, None)

    def compare(self, problem, rank, searched, checks, core, expected=None):
        reference = FiniteWeakReference(problem, rank, searched, checks, core)
        wanted = reference.enumerate()
        if expected is not None:
            self.assertEqual(len(wanted), expected)
        K = problem.R0.ideal(core)
        modes = [('zero quotient', None)] if K.is_zero() else [
            ('zero quotient', None), ('frozen quotient', code.JDat(problem, K))]
        for name, quotient in modes:
            with self.subTest(quotient=name):
                families = list(problem.get_ideals_for_tm(
                    rank, tuple(searched), tuple(checks), Jxi=(K, 0), mod=quotient,
                    square_tests=()))
                actual, zero_fibers = reference.specialize_search(families)
                self.assertEqual(actual, wanted,
                                 'missing=%d unexpected=%d' % (len(wanted-actual), len(actual-wanted)))
                if any(xi for _, xi in families):
                    self.assertGreater(zero_fibers, 0)
        schedule = [[degree for degree in searched if sum(degree) == total]
                    for total in sorted({sum(degree) for degree in searched})]
        for mode in (('individual', 100), 'together'):
            with self.subTest(sequence_mode=mode):
                families = list(code.search_by_sequence(
                    problem, rank, schedule, Jxi=(K, 0), mode=mode, test_squares=False))
                actual, _ = reference.specialize_search(families)
                self.assertEqual(actual, wanted,
                                 'missing=%d unexpected=%d' % (len(wanted-actual), len(actual-wanted)))
        return len(wanted)

    def bilinear_problem(self, field=None):
        field = GF(5) if field is None else field
        xs, ys = code.get_defining_variables(field, (2, 2))
        return code.BorderApolarity((xs[0]*ys[0]+xs[1]*ys[1], (2, 2), matrix(ZZ, 0, 4), []))

    def raising_problem(self, tensor_degree):
        P = PolynomialRing(GF(5), 'a,b,c')
        operator = matrix(GF(5), 3, 3, {(0, 1): 1})
        return code.BorderApolarity((P.gen(2)**tensor_degree, (3,),
                                     matrix(ZZ, [[-1, 0, 0]]), [-operator.T]))

    def chain_problem(self):
        # The induced raising action on these quadrics has order at most seven;
        # characteristic seven preserves its characteristic-zero coefficients.
        P = PolynomialRing(GF(7), 'a,b,c,d')
        operator = matrix(GF(7), 4, 4, {(0, 1): 1, (1, 2): 1, (2, 3): 1})
        return code.BorderApolarity((P.gen(3), (4,),
                                     matrix(ZZ, [[-6, -4, -2, 0]]), [-operator.T]))

    def test_bilinear_zero_core_exhausts_all_31_planes(self):
        self.compare(self.bilinear_problem(), 2, ((1, 1),), ((2, 1), (1, 2)), [], 31)

    def test_bilinear_nonmonomial_core_exhausts_all_six_extensions(self):
        problem = self.bilinear_problem()
        a, b, c, d = problem.R0.gens()
        self.compare(problem, 2, ((1, 1),), ((2, 1), (1, 2)), [a*d+b*c], 6)

    def test_individual_join_exhausts_all_343_component_choices(self):
        self.compare(self.bilinear_problem(GF(2)), 2, ((2, 0), (1, 1), (0, 2)), (), [], 343)

    def test_individual_join_preserves_two_nonmonomial_core_components(self):
        problem = self.bilinear_problem(GF(2))
        a, b, c, d = problem.R0.gens()
        self.compare(problem, 2, ((2, 0), (1, 1), (0, 2)), (),
                     [a*a+a*b+b*b, a*d+b*c], 21)

    def test_raising_zero_core_matches_exhaustive_subspaces(self):
        self.compare(self.raising_problem(2), 3, ((2,),), ((3,),), [], 3)

    def test_raising_nonmonomial_core_matches_exhaustive_extensions(self):
        problem = self.raising_problem(2)
        a, b, c = problem.R0.gens()
        self.compare(problem, 3, ((2,),), ((3,),), [a*a, a*b+a*c], 1)

    def test_coupled_degrees_exhaust_all_31_extensions(self):
        self.compare(self.raising_problem(1), 2, ((1,), (2,)), ((3,),), [], 31)

    def test_coupled_degrees_preserve_nonmonomial_frozen_core(self):
        problem = self.raising_problem(1)
        a, b, c = problem.R0.gens()
        self.compare(problem, 2, ((1,), (2,)), ((3,),), [a, b*b+b*c], 1)

    def test_long_raising_chain_exhausts_all_three_subspaces(self):
        self.compare(self.chain_problem(), 8, ((2,),), ((3,),), [], 3)

    def test_long_raising_chain_preserves_nonmonomial_core(self):
        problem = self.chain_problem()
        a, b, c, d = problem.R0.gens()
        self.compare(problem, 8, ((2,),), ((3,),), [a*c-b*b/2], 2)


if __name__ == '__main__':
    unittest.main(verbosity=2)

"""Independent product-space oracles and exact square-relaxation regressions.

The finite-field checks form actual polynomial products, including repeated
factors.  They do not derive square pivots from the flag generator being tested.
The rational LP checks exercise both ordinary and frozen-core integrations.
"""
import contextlib
import io
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import DiGraph, GF, PolynomialRing, QQ, VectorSpace, matrix

from audit.exact import ExactBinaryProgram
from audit.support import load_code

code, _ = load_code()


def last_pivots(space):
    return {space.degree()-1-i for i in space.basis_matrix()[:, ::-1].pivots()}


def all_subspaces(field, dimension):
    ambient = VectorSpace(field, dimension)
    return [U for d in range(dimension+1) for U in ambient.subspaces(d)]


def initial_ideal(ideal):
    return ideal.ring().ideal([p.lm() for p in ideal.groebner_basis(algorithm='libsingular:std') if p])


def fix_bit(program, key, value):
    if value:
        if not program.get_max(key):
            return False
        if not program.get_min(key):
            program.set_min(key, 1)
    else:
        if program.get_min(key):
            return False
        if program.get_max(key):
            program.set_max(key, 0)
    return True


class ProductFlagSoundness(unittest.TestCase):
    def test_symmetric_square_all_binary_and_ternary_subspaces(self):
        count, relations = 0, 0
        for field in (GF(2), GF(3)):
            ring = PolynomialRing(field, 'x,y')
            x, y = ring.gens()
            basis = [x*x, x*y, y*y]
            target = [x**4, x**3*y, x*x*y*y, x*y**3, y**4]
            pairs = list(combinations_with_replacement(range(3), 2))
            indices = {pair: i for i, pair in enumerate(pairs)}
            multiplication = matrix(field, len(target), len(pairs), lambda i, j:
                                    (basis[pairs[j][0]]*basis[pairs[j][1]]).monomial_coefficient(target[i]))
            graph = DiGraph()
            graph.add_vertices(range(len(pairs)))
            for i, j in pairs:
                if j < 2:
                    graph.add_edge(indices[i, j], indices[i, j+1])
                if i < j:
                    graph.add_edge(indices[i, j], indices[i+1, j])
            inequalities = list(code.get_flag_inequalities2(multiplication, graph))
            for U in all_subspaces(field, 3):
                pivots = last_pivots(U)
                formal_pivots = {k for k, (i, j) in enumerate(pairs) if i in pivots and j in pivots}
                formal, images = [], []
                for u, v in combinations_with_replacement(U.basis(), 2):
                    # Ordinary symmetric powers include the coefficient 2 on
                    # cross terms of a square; it vanishes in characteristic 2.
                    formal.append([u[i]*v[j]+(u[j]*v[i] if i != j else 0) for i, j in pairs])
                    f = ring.sum(c*b for c, b in zip(u, basis))
                    g = ring.sum(c*b for c, b in zip(v, basis))
                    images.append([(f*g).monomial_coefficient(m) for m in target])
                symmetric = matrix(field, len(formal), len(pairs), formal).row_space()
                image = matrix(field, len(images), len(target), images).row_space()
                self.assertEqual(symmetric.dimension(), U.dimension()*(U.dimension()+1)//2)
                self.assertEqual(last_pivots(symmetric), formal_pivots)
                square_pivots = last_pivots(image)
                for rows, columns in inequalities:
                    self.assertLessEqual(len(formal_pivots.intersection(columns)),
                                         len(square_pivots.intersection(rows)))
                    relations += 1
                count += 1
        self.assertEqual(count, 44)
        self.assertEqual(relations, 308)

    def test_tensor_products_all_binary_and_ternary_subspaces(self):
        count = 0
        for field in (GF(2), GF(3)):
            ring = PolynomialRing(field, 'x,y')
            x, y = ring.gens()
            left, right = [x, y], [x*x, x*y, y*y]
            target = [x**3, x*x*y, x*y*y, y**3]
            pairs = list(product(range(2), range(3)))
            indices = {pair: i for i, pair in enumerate(pairs)}
            multiplication = matrix(field, len(target), len(pairs), lambda i, j:
                                    (left[pairs[j][0]]*right[pairs[j][1]]).monomial_coefficient(target[i]))
            graph = DiGraph()
            graph.add_vertices(range(len(pairs)))
            for i, j in pairs:
                if i < 1:
                    graph.add_edge(indices[i, j], indices[i+1, j])
                if j < 2:
                    graph.add_edge(indices[i, j], indices[i, j+1])
            inequalities = list(code.get_flag_inequalities2(multiplication, graph))
            for U, V in product(all_subspaces(field, 2), all_subspaces(field, 3)):
                up, vp = last_pivots(U), last_pivots(V)
                formal_pivots = {k for k, (i, j) in enumerate(pairs) if i in up and j in vp}
                rows = []
                for u, v in product(U.basis(), V.basis()):
                    f = ring.sum(c*b for c, b in zip(u, left))
                    g = ring.sum(c*b for c, b in zip(v, right))
                    rows.append([(f*g).monomial_coefficient(m) for m in target])
                square_pivots = last_pivots(matrix(field, len(rows), len(target), rows).row_space())
                for rows, columns in inequalities:
                    self.assertLessEqual(len(formal_pivots.intersection(columns)),
                                         len(square_pivots.intersection(rows)))
                count += 1
        self.assertEqual(count, 248)


class SquareCutRegressions(unittest.TestCase):
    def setUp(self):
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()

    def tearDown(self):
        self.output.__exit__(None, None, None)

    def problem(self):
        ring = PolynomialRing(QQ, 'x,y,z')
        return code.BorderApolarity((ring.gen(2)**2, (3,), matrix(QQ, 0, 3), []))

    def test_square_pivot_cannot_leave_the_ordinary_initial_ideal(self):
        problem = self.problem()
        x, y, z = problem.R0.gens()
        lp = problem.zero.get_linear_program(2, ((2,),), square_tests=((2,),))
        program = ExactBinaryProgram(lp)
        for p in problem.zero.get_vs((2,)):
            self.assertTrue(fix_bit(program, p.lm(), p.lm() != x*x))
            self.assertTrue(fix_bit(program, (p.lm(), 2), p.lm() == x*x))
        # The old relaxation allowed ordinary pivots xy,xz,y²,yz but square
        # pivot x².  This contradicts in(I²) <= in(I).
        self.assertFalse(program.feasible())

    def test_checked_component_pivots_also_generate_square_pivots(self):
        problem = self.problem()
        x, y, z = problem.R0.gens()
        lp = problem.zero.get_linear_program(2, ((0,),), ((1,),), square_tests=((2,),))
        program = ExactBinaryProgram(lp)
        for p in problem.zero.get_vs((1,)):
            self.assertTrue(fix_bit(program, p.lm(), p.lm() == x))
        for p in problem.zero.get_vs((2,)):
            self.assertTrue(fix_bit(program, (p.lm(), 2), p.lm() == y*y))
        # Product cuts previously used only searched degrees, omitting tmcs.
        self.assertFalse(program.feasible())

    def test_actual_nonmonomial_frozen_ideal_lifts_to_the_relaxation(self):
        xs, ys = code.get_defining_variables(QQ, (2, 2))
        problem = code.BorderApolarity((xs[0]*ys[0]+xs[1]*ys[1], (2, 2), matrix(QQ, 0, 4), []))
        ring = problem.R0
        a, b, c, d = ring.gens()
        core = ring.ideal(a*a-b*b, c*c-d*d)
        ideal = core+ring.ideal(a*c-b*d, a*d-b*c)
        ordinary_initial, square_initial = initial_ideal(ideal), initial_ideal(ideal**2)
        searched, checked, squares = ((1, 1),), ((2, 1), (1, 2)), ((2, 2),)
        for frozen in (problem.zero, code.JDat(problem, core)):
            lp = frozen.get_linear_program(2, searched, checked, square_tests=squares)
            program = ExactBinaryProgram(lp)
            for degree in searched+checked:
                for p in frozen.get_vs(degree):
                    bit = code.liftR(p.lm(), ring) in ordinary_initial
                    self.assertTrue(fix_bit(program, p.lm(), bit))
            for degree in squares:
                for p in problem.zero.get_vs(degree):
                    bit = p.lm() in square_initial
                    self.assertTrue(fix_bit(program, (p.lm(), 2), bit))
            self.assertTrue(program.feasible())

    def test_all_binary_and_ternary_quotient_subspaces_with_nonmonomial_core(self):
        count = 0
        for field in (GF(2), GF(3)):
            xs, ys = code.get_defining_variables(field, (2, 2))
            problem = code.BorderApolarity((xs[0]*ys[0]+xs[1]*ys[1],
                                           (2, 2), matrix(field, 0, 4), []))
            ring = problem.R0
            a, b, c, d = ring.gens()
            core = ring.ideal(a*a-b*b, c*c-d*d)
            # This annihilator basis follows directly from contraction with
            # ac+bd; it is independent of JDat's quotient bases and its flags.
            annihilator = (a*d, b*c, a*c-b*d)
            searched, checked = ((1, 1),), ((2, 1), (1, 2))
            squares = ((4, 0), (3, 1), (2, 2), (1, 3), (0, 4))
            data_cases = (problem.zero, code.JDat(problem, core))
            structural = [data.get_linear_program_except_r(
                searched, checked, relation_size_bound=1,
                square_tests=squares, search_bound=1) for data in data_cases]
            for U in all_subspaces(field, 3):
                generators = [ring.sum(c*p for c, p in zip(row, annihilator))
                              for row in U.basis()]
                ideal = core+ring.ideal(generators)
                ordinary_initial = initial_ideal(ideal)
                square_initial = initial_ideal(ideal**2)
                for data, lp in zip(data_cases, structural):
                    program = ExactBinaryProgram(lp)
                    for degree in searched+checked:
                        for p in data.get_vs(degree):
                            bit = code.liftR(p.lm(), ring) in ordinary_initial
                            self.assertTrue(fix_bit(program, p.lm(), bit))
                    for degree in squares:
                        for p in problem.zero.get_vs(degree):
                            bit = p.lm() in square_initial
                            self.assertTrue(fix_bit(program, (p.lm(), 2), bit))
                    # Every actual ideal must lift, even when the flag budget
                    # is one: direct implications and whole-map rank bounds
                    # are necessary independently of that enumeration budget.
                    self.assertTrue(program.feasible(), (field, U, bool(data.J)))
                    count += 1
        self.assertEqual(count, 88)


if __name__ == '__main__':
    unittest.main()

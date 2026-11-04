"""Ideal-only families have exact rings and preserve inherited parameter axes."""
import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import PolynomialRing, QQ, matrix
from audit.support import load_code

code, _ = load_code()


class IdealFamilyTests(unittest.TestCase):
    def setUp(self):
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()
        R = PolynomialRing(QQ, 'x,y,z,w')
        self.problem = code.BorderApolarity((R.gen(3)**2, (4,), matrix(QQ, 0, 4), []))

    def tearDown(self):
        self.output.__exit__(None, None, None)

    def fiber(self, ideal, parameters):
        R = self.problem.R0
        self.assertEqual(len(parameters), ideal.ring().ngens()-self.problem.nvars)
        specialize = ideal.ring().hom(R.gens()+tuple(R(c) for c in parameters), R)
        return R.ideal([specialize(p) for p in ideal.gens()])

    def test_parameter_arity_is_exact_even_when_some_coordinates_are_unused(self):
        problem = self.problem
        for count in (0, 1, 2, 3, 5):
            with self.subTest(parameters=count):
                R = problem.get_ring(count)
                self.assertEqual(R.ngens(), problem.nvars+count)
                self.assertEqual(problem.num_params(R.ideal([])), count)
                self.assertIs(R, problem.get_ring(count))
        R = problem.get_ring(3)
        t0, t1, t2 = R.gens()[problem.nvars:]
        J = R.ideal(t0+t1)
        self.assertEqual(problem.num_params(J), 3)
        self.assertEqual(problem.family_dimension(J), 2)

    def test_join_keeps_an_unused_shared_prefix_and_independent_fresh_tails(self):
        problem = self.problem
        R = problem.get_ring(2)
        x, y, z, w, shared, tail = R.gens()
        left, _ = problem.quick_simplify((R.ideal(x+tail*z), [R.one()]), starti=1)
        right, _ = problem.quick_simplify((R.ideal(y+tail*z), [R.one()]), starti=1)
        self.assertEqual(problem.num_params(left), 2)
        self.assertEqual(problem.num_params(right), 2)
        # The inherited axis is absent from both lists of generators, but
        # remains the shared prefix rather than becoming a child's fresh axis.
        for child in (left, right):
            inherited = child.ring().gen(problem.nvars)
            self.assertTrue(all(p.degree(inherited) == 0 for p in child.gens()))
        joined = problem.sum_ideals([left, right], common_params=1)
        self.assertEqual(problem.num_params(joined), 3)
        self.assertEqual(joined.ring().ngens(), problem.nvars+3)
        x, y, z, w = problem.R0.gens()
        expected = problem.R0.ideal(x+z, y+2*z)
        for inherited in (0, 1, -2):
            self.assertEqual(self.fiber(joined, (inherited, 1, 2)), expected)
        self.assertNotEqual(expected, problem.R0.ideal(x+z, y+z))

    def test_child_coefficient_simplification_preserves_its_inherited_axis(self):
        problem = self.problem
        R = problem.get_ring(2)
        x, y, z, w, shared, tail = R.gens()
        left, _ = problem.quick_simplify(
            (R.ideal(shared*x+tail*z, tail), [R.one()]), starti=1)
        right, _ = problem.quick_simplify((R.ideal(y+tail*z), [R.one()]), starti=1)
        self.assertEqual(problem.num_params(left), 1)
        self.assertEqual(problem.num_params(right), 2)
        joined = problem.sum_ideals([left, right], common_params=1)
        self.assertEqual(problem.num_params(joined), 2)
        x, y, z, w = problem.R0.gens()
        # No inversion of the inherited coefficient is allowed: at zero
        # the first child's generator disappears, independently of the tail.
        self.assertEqual(self.fiber(joined, (0, 2)), problem.R0.ideal(y+2*z))
        self.assertEqual(self.fiber(joined, (1, 2)), problem.R0.ideal(x, y+2*z))

    def test_parameter_conditions_are_reduced_before_renaming_surviving_axes(self):
        problem = code.BorderApolarity(code.matrixmult_ti(2, 2, 2))
        R = problem.get_ring(2)
        old_t0, old_t1 = R.gens()[problem.nvars:]
        J = R.ideal(old_t0-1, old_t1*R.gen(0)**2)
        simplified, conditions = problem.quick_simplify((J, [old_t1]))
        target = problem.get_ring(1)
        parameter = target.gen(problem.nvars)
        self.assertEqual(simplified.ring(), target)
        self.assertEqual(simplified, target.ideal(target.gen(0)**2*parameter))
        # The old t1 becomes the new t0. Reducing that renamed coordinate
        # against the OLD equation t0-1 would wrongly turn this factor into1.
        self.assertEqual(conditions, [target.one(), parameter])

    def test_shared_prefix_equation_is_preserved_when_children_are_joined(self):
        problem = self.problem
        R = problem.get_ring(2)
        x, y, z, w, shared, tail = R.gens()
        left, _ = problem.quick_simplify(
            (R.ideal(x+tail*z, shared), [R.one()]), starti=1)
        right, _ = problem.quick_simplify(
            (R.ideal(shared*y+tail*z), [R.one()]), starti=1)
        self.assertEqual(problem.num_params(left), 2)
        joined = problem.sum_ideals([left, right], common_params=1)
        self.assertEqual(problem.num_params(joined), 3)
        x, y, z, w = problem.R0.gens()
        self.assertEqual(self.fiber(joined, (0, 1, 0)), problem.R0.ideal(x+z))
        self.assertEqual(self.fiber(joined, (0, 1, 2)), problem.R0.ideal(x, z))
        self.assertEqual(self.fiber(joined, (1, 1, 0)), problem.R0.ideal(1))

    def test_simplification_preserves_nonreduced_parameter_base(self):
        problem = self.problem
        R = problem.get_ring(3)
        x, y, z, w, t0, t1, t2 = R.gens()
        J = R.ideal(t0*t0, t0*x)
        simplified, conditions = problem.quick_simplify((J, [R.one()]), starti=3)
        self.assertEqual(problem.num_params(simplified), 3)
        self.assertEqual(simplified, J)
        self.assertEqual(conditions, [R.one()])
        base, _ = problem.get_param_ideal(simplified)
        parameter = base.ring().gen(0)
        self.assertEqual(base.reduce(parameter**2), 0)
        self.assertNotEqual(base.reduce(parameter), 0)
        # A nilpotent parameter is retained scheme-theoretically, while
        # its geometric zero fiber has no remaining physical generator.
        self.assertTrue(self.fiber(simplified, (0, 5, -2)).is_zero())

    def test_family_serialization_recovers_three_parameter_ring_without_capacity_padding(self):
        problem = self.problem
        R = problem.get_ring(3)
        x, y, z, w, t0, t1, t2 = R.gens()
        J = R.ideal(t0*x+t2*y, t1*t1-t1)
        conditions = [R.one(), t0+1]
        with tempfile.TemporaryDirectory() as directory:
            path = str(Path(directory)/'family.txt')
            code.write_JS(J, conditions, path)
            recovered, recovered_conditions = code.read_JS(problem, path)
        self.assertEqual(recovered.ring(), R)
        self.assertEqual(problem.num_params(recovered), 3)
        self.assertEqual(recovered, J)
        self.assertEqual(recovered_conditions, conditions)

    def test_serialization_preserves_unused_inherited_axes_and_parameter_conditions(self):
        problem = self.problem
        R = problem.get_ring(3)
        x, y, z, w, t0, t1, t2 = R.gens()
        J = R.ideal(x+t0*z)
        conditions = [R.one(), t1+1]
        # t1 occurs only in the condition list; t2 occurs nowhere. Their
        # positions still belong to the inherited base of a subsequent join.
        with tempfile.TemporaryDirectory() as directory:
            path = str(Path(directory)/'shared-family.txt')
            code.write_JS(J, conditions, path)
            recovered, recovered_conditions = code.read_JS(problem, path)
        self.assertEqual(recovered.ring(), R)
        self.assertEqual(problem.num_params(recovered), 3)
        self.assertEqual(recovered_conditions, conditions)
        child_ring = problem.get_ring(4)
        child = child_ring.ideal(child_ring.gen(1)+child_ring.gen(7)*child_ring.gen(2))
        joined = problem.sum_ideals([recovered, child], common_params=3)
        self.assertEqual(problem.num_params(joined), 4)
        x, y, z, w = problem.R0.gens()
        self.assertEqual(self.fiber(joined, (1, 4, 7, 2)), problem.R0.ideal(x+z, y+2*z))

    def test_saved_variable_names_map_generators_and_conditions_by_position(self):
        problem = self.problem
        R = PolynomialRing(QQ, ('X', 'Y', 'Z', 'W', 'alpha', 'beta', 'gamma'),
                           order=problem.get_ring(3).term_order())
        x, y, z, w, alpha, beta, gamma = R.gens()
        with tempfile.TemporaryDirectory() as directory:
            path = str(Path(directory)/'named-family.txt')
            code.write_JS(R.ideal(x+alpha*z, gamma*y), [R.one(), beta+2], path)
            recovered, conditions = code.read_JS(problem, path)
        canonical = problem.get_ring(3)
        x, y, z, w, t0, t1, t2 = canonical.gens()
        self.assertEqual(recovered.ring(), canonical)
        self.assertEqual(recovered, canonical.ideal(x+t0*z, t2*y))
        self.assertEqual(conditions, [canonical.one(), t1+2])

    def test_historical_family_file_infers_exact_arity_from_occurring_indices(self):
        problem = self.problem
        R = problem.get_ring(3)
        x, y, z, w, t0, t1, t2 = R.gens()
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'historical-family.txt'
            path.write_text('1\n\n%s\n' % (x+t2*z))
            recovered, conditions = code.read_JS(problem, str(path))
        self.assertEqual(recovered.ring(), R)
        self.assertEqual(problem.num_params(recovered), 3)
        self.assertEqual(recovered, R.ideal(x+t2*z))
        self.assertEqual(conditions, [R.one()])

    def test_tangent_helpers_and_normal_bases_take_the_ideal_itself(self):
        R = PolynomialRing(QQ, 'x,y,z')
        problem = code.BorderApolarity((R.gen(2)**2, (3,), matrix(QQ, 0, 3), []))
        x, y, z = problem.R0.gens()
        point = problem.R0.ideal(x, y)
        family = code.IdealFamily(problem, point)
        self.assertEqual(family.normal_basis_tm((2,)), [z*z])
        flattened, _ = family.forget_xs()
        self.assertEqual(flattened, point)
        equations = problem.bounded_tangent_space_equations(point, ((1,), (2,)))
        self.assertEqual(equations.ncols()-equations.rank(), 2)
        maps = problem.bounded_Hom_complex0(point, k=1)
        self.assertEqual(maps[0].nrows()-maps[0].rank(), 2)
        self.assertTrue((maps[0]*maps[1]).is_zero())
        relative = problem.bounded_Hom_complex0(point, I=point)
        self.assertEqual(relative[0].nrows()-relative[0].rank(), 0)


if __name__ == '__main__':
    unittest.main()

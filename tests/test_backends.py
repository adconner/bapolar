"""Public backend selection must preserve coverage and never fall back silently."""
import contextlib
import io
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import GF, QQ, ZZ, matrix
from audit.support import load_code
from test_foundation_enumeration import FiniteWeakReference
from z3_backend import Z3BinaryProgram
from scip_lazy import LazyBinaryProgram

code, namespace = load_code()


class PublicBackendTests(unittest.TestCase):
    def setUp(self):
        self.output = contextlib.redirect_stdout(io.StringIO())
        self.output.__enter__()

    def tearDown(self):
        self.output.__exit__(None, None, None)

    def problem(self, field=QQ, backend='scip_eager', point=False):
        a, b = code.get_defining_variables(field, (2, 2))
        T = a[0]*b[0] if point else a[0]*b[0]+a[1]*b[1]
        return code.BorderApolarity((T, (2, 2), matrix(ZZ, 0, 4), []), backend=backend)

    def test_instance_default_and_call_override_are_local(self):
        choices = ('z3', 'scip_eager', 'scip_lazy')
        for default in choices:
            problem = self.problem(backend=default)
            for override in (None,)+choices:
                selected = default if override is None else override
                options = {} if override is None else {'backend': override}
                with self.subTest(default=default, options=options):
                    with patch.dict(namespace, BinaryProgram=Mock(
                            wraps=code.BinaryProgram)), patch(
                            'z3_backend.Z3BinaryProgram', wraps=Z3BinaryProgram) as z3_factory, patch(
                            'scip_lazy.LazyBinaryProgram', wraps=LazyBinaryProgram) as lazy_factory:
                        scip_factory = namespace['BinaryProgram']
                        self.assertEqual(list(problem.get_ideals_for_tm(
                            1, ((1, 1),), ((2, 1), (1, 2)), **options)), [])
                        self.assertEqual(scip_factory.call_count, int(selected == 'scip_eager'))
                        self.assertEqual(z3_factory.call_count, int(selected == 'z3'))
                        self.assertEqual(lazy_factory.call_count, int(selected == 'scip_lazy'))
                    self.assertEqual(problem.backend, default)

    def test_invalid_backend_and_unsupported_cut_modes_raise(self):
        a, b = code.get_defining_variables(QQ, (2, 2))
        info = (a[0]*b[0], (2, 2), matrix(QQ, 0, 4), [])
        for backend in ('unknown', 'scip', 'eager', 'lazy', 'hybrid', 'resolve'):
            with self.subTest(backend=backend):
                with self.assertRaisesRegex(ValueError, 'backend must be'):
                    code.BorderApolarity(info, backend=backend)
        problem = code.BorderApolarity(info, backend='z3')
        with self.assertRaisesRegex(ValueError, 'backend must be'):
            list(problem.get_ideals_for_tm(1, backend='unknown'))
        for strategy in ('lazy', 'hybrid', 'resolve'):
            with self.subTest(strategy=strategy):
                with patch.object(problem.zero, 'get_vss',
                                  side_effect=AssertionError('model work before validation')):
                    with self.assertRaisesRegex(TypeError, 'cut_strategy'):
                        list(problem.get_ideals_for_tm(1, ((1, 1),), cut_strategy=strategy))
        for wrapper, options in ((code.full_search, {'deg_bound': 0}),
                                 (code.full_search_by_deg, {'deg_bound': 0}),
                                 (code.search_by_sequence, {'tmss': []})):
            with self.subTest(wrapper=wrapper.__name__):
                with self.assertRaisesRegex(ValueError, 'backend must be'):
                    list(wrapper(problem, 1, backend='unknown', **options))

    def test_frozen_and_unfrozen_parameter_families_match_exhaustive_reference(self):
        problem = self.problem(GF(3))
        a, b, c, d = problem.R0.gens()
        searched, checked = ((1, 1),), ((2, 1), (1, 2))
        for generators, count in (([], 13), ([a*d+b*c], 4)):
            reference = FiniteWeakReference(problem, 2, searched, checked, generators)
            expected = reference.enumerate()
            self.assertEqual(len(expected), count)
            K = problem.R0.ideal(generators)
            core = code.JDat(problem, K)
            for backend in ('z3', 'scip_eager', 'scip_lazy'):
                for mod in (None, core):
                    with self.subTest(core=bool(generators), backend=backend, quotient=mod is core):
                        families = list(problem.get_ideals_for_tm(
                            2, searched, checked, J=K, mod=mod, backend=backend))
                        actual, zero_fibers = reference.specialize_search(families)
                        self.assertEqual(actual, expected)
                        self.assertGreater(zero_fibers, 0)

    def test_public_z3_with_intrinsic_integer_dimensions(self):
        problem = self.problem(GF(3), backend='z3')
        searched, checked = ((1, 1),), ((2, 1), (1, 2))
        reference = FiniteWeakReference(problem, 2, searched, checked, [])
        statistics = {}
        families = list(problem.get_ideals_for_tm(
            2, searched, checked, subspace_budget=4, cut_statistics=statistics))
        self.assertGreater(statistics['subspaces']['extra_spaces'], 0)
        actual, _ = reference.specialize_search(families)
        self.assertEqual(actual, reference.enumerate())

    def test_audit_import_is_the_production_backend(self):
        from audit.exact import ExactBinaryProgram
        self.assertIs(ExactBinaryProgram, Z3BinaryProgram)

    def test_all_staged_entry_points_use_selected_backend_for_components_and_joins(self):
        for backend in ('z3', 'scip_lazy'):
            for inherited in (False, True):
                problem = self.problem(backend=backend if inherited else 'scip_eager', point=True)
                options = {} if inherited else {'backend': backend}
                a, b, c, d = problem.R0.gens()
                expected = problem.R0.ideal(b, d)
                schedule = [[(1, 0), (0, 1)], [(1, 1)]]
                for wrapper, extra in ((code.full_search, {'deg_bound': 2}),
                                       (code.full_search_by_deg, {'deg_bound': 2}),
                                       (code.search_by_sequence, {'tmss': schedule})):
                    for mode in ('together', ('individual', 1)):
                        with self.subTest(backend=backend, inherited=inherited,
                                          wrapper=wrapper.__name__, mode=mode):
                            with patch.dict(namespace, BinaryProgram=Mock(
                                    side_effect=AssertionError('silent eager SCIP fallback'))), patch(
                                    'z3_backend.Z3BinaryProgram', wraps=Z3BinaryProgram) as z3_factory, patch(
                                    'scip_lazy.LazyBinaryProgram', wraps=LazyBinaryProgram) as lazy_factory:
                                families = list(wrapper(problem, 1, mode=mode, **extra, **options))
                            self.assertEqual(len(families), 1)
                            J = families[0]
                            self.assertEqual(problem.num_params(J), 0)
                            self.assertEqual(problem.R0.ideal(J.gens()), expected)
                            factory = z3_factory if backend == 'z3' else lazy_factory
                            unused = lazy_factory if backend == 'z3' else z3_factory
                            self.assertEqual(unused.call_count, 0)
                            self.assertGreaterEqual(factory.call_count, 1 if mode == 'together' else 4)

    def test_joint_trilinear_capacity_preserves_all_six_coordinate_choices(self):
        a, b, c = code.get_defining_variables(GF(3), (2, 2, 2))
        T = a[0]*b[0]*c[0]+a[1]*b[1]*c[1]
        weights = matrix(ZZ, [[-1, 0, 1, 0, 0, 0], [0, -1, 0, 1, 0, 0],
                              [-1, 0, 0, 0, 1, 0], [0, -1, 0, 0, 0, 1]])
        problem = code.BorderApolarity((T, (2, 2, 2), weights, []))
        searched = ((1, 1, 0), (1, 0, 1), (0, 1, 1))
        reference = FiniteWeakReference(problem, 3, searched, ((1, 1, 1),), [])
        expected = reference.enumerate()
        self.assertEqual(len(expected), 6)  # Two of the eight independent triples fail (111).
        for backend in ('z3', 'scip_eager', 'scip_lazy'):
            with self.subTest(backend=backend):
                families = list(code.search_by_sequence(
                    problem, 3, [list(searched)], mode=('individual', 1), backend=backend))
                actual, _ = reference.specialize_search(families)
                self.assertEqual(actual, expected)

    def test_public_z3_unknown_is_an_error_not_an_exclusion(self):
        import z3
        problem = self.problem(backend='z3')
        undecided = SimpleNamespace(add=lambda *args: None,
                                    check=lambda *args: z3.unknown,
                                    reason_unknown=lambda: 'test interruption')
        with patch('z3_backend.z3.Solver', return_value=undecided):
            with self.assertRaisesRegex(RuntimeError, 'Z3 returned unknown: test interruption'):
                list(problem.get_ideals_for_tm(1, ((1, 1),)))


if __name__ == '__main__':
    unittest.main(verbosity=2)

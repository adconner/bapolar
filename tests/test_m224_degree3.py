"""A saved explicit rank-12 truncated ideal, including pure components."""
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from audit.check_m224_degree3 import ARTIFACT, code, verify


class M224DegreeThreeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.problem = code.BorderApolarity(code.matrixmult_ti(2, 2, 4))
        cls.data = json.loads(ARTIFACT.read_text())
        cls.generators = [cls.problem.R0(p) for p in cls.data['generators']]

    def test_full_degree_three_hilbert_function_and_ideal_conditions(self):
        result = verify(self.problem, self.generators)
        self.assertEqual(result['all_degree_components_checked'], 20)
        self.assertEqual(result['apolar_generators_checked'], 162)
        cubic = [row for row in result['hilbert_function'] if sum(row['degree']) == 3]
        self.assertEqual(len(cubic), 10)
        self.assertEqual({row['quotient_dimension'] for row in cubic}, {12})
        pure_a = next(row for row in result['hilbert_function'] if row['degree'] == (2, 0, 0))
        self.assertEqual(pure_a['ideal_dimension'], 0)
        self.assertEqual(pure_a['quotient_dimension'], 10)

    def test_omitting_pure_a_cubic_padding_is_detected(self):
        incomplete = [p for p in self.generators if self.problem.polynomial_tm(p) != (3, 0, 0)]
        self.assertEqual(len(incomplete), 154)
        with self.assertRaisesRegex(AssertionError, 'wrong Hilbert function'):
            verify(self.problem, incomplete)


if __name__ == '__main__':
    unittest.main(verbosity=2)

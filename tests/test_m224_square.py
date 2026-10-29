"""A full frozen core rejected by an independently certified square rank."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from audit.check_m224_squares import verify_square


class M224SquareTest(unittest.TestCase):
    def test_saved_degree_three_ideal_fails_quartic_square(self):
        result = verify_square()
        self.assertEqual(result['square_quotient_dimension_QQ'], 209)
        self.assertEqual(result['certified_jet_rank'], 216)
        self.assertTrue(result['excluded_from_generic_rank12_point_component'])


if __name__ == '__main__':
    unittest.main(verbosity=2)

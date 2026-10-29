"""The independent audit must not silently turn dimension variables into bits."""
import itertools
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import MixedIntegerLinearProgram
from audit.exact import ExactBinaryProgram


class ExactAuxiliaryTests(unittest.TestCase):
    def test_integer_auxiliaries_match_exhaustive_lifting(self):
        for bits in itertools.product((0, 1), repeat=2):
            lp = MixedIntegerLinearProgram(solver='SCIP')
            lp.set_binary(lp.default_variable())
            dimensions = lp.new_variable(integer=True, nonnegative=True)
            lp.set_max(dimensions['S'], 3)
            lp.set_min(dimensions['T'], -1)
            lp.set_max(dimensions['T'], 2)
            lp.add_constraint(dimensions['S'] == 3*lp['x']+2*lp['y'])
            lp.add_constraint(dimensions['T']+dimensions['S'] >= 2)
            lp.add_constraint(dimensions['T']-lp['y'] <= 1)
            program = ExactBinaryProgram(lp)
            for key, bit in zip(('x', 'y'), bits):
                if bit:
                    program.set_min(key, 1)
                else:
                    program.set_max(key, 0)
            expected = any(s == 3*bits[0]+2*bits[1] and t+s >= 2 and t-bits[1] <= 1
                           for s in range(4) for t in range(-1, 3))
            with self.subTest(bits=bits):
                self.assertEqual(program.feasible(), expected)
                if expected:
                    self.assertEqual(dict(program.extend()), dict(zip(('x', 'y'), bits)))

    def test_continuous_auxiliaries_fail_explicitly(self):
        lp = MixedIntegerLinearProgram(solver='SCIP')
        lp.set_binary(lp.default_variable())
        continuous = lp.new_variable(real=True)
        lp.add_constraint(lp['x']+continuous['S'] >= 1)
        with self.assertRaisesRegex(ValueError, 'integer variables'):
            ExactBinaryProgram(lp)


if __name__ == '__main__':
    unittest.main()

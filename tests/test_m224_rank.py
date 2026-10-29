"""Rectangular (111) indexing checked against literal generator products."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sage.all import GF, QQ, random_matrix, set_random_seed
from audit.check_m224 import direct_111_map, embed_complement


class Rectangular111Tests(unittest.TestCase):
    def test_complement_intersection_equals_direct_multiplication(self):
        set_random_seed(224)
        for F in (QQ, GF(2), GF(3)):
            for dims in ((2, 3, 4), (3, 2, 2), (1, 2, 3)):
                bases = []
                spaces = []
                for pair in ((0, 1), (0, 2), (1, 2)):
                    n = dims[pair[0]]*dims[pair[1]]
                    S = random_matrix(F, max(0, n-2), n).row_space().basis_matrix()
                    bases.append(S)
                    spaces.append(embed_complement(S, pair, dims, F))
                quotient = spaces[0].intersection(spaces[1]).intersection(spaces[2])
                M = direct_111_map(bases, dims, F)
                self.assertEqual(quotient.dimension(), M.ncols()-M.rank())


if __name__ == '__main__':
    unittest.main(verbosity=2)

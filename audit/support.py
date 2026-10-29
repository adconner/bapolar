"""Load the existing Sage attach-style sources without an interactive session."""
from pathlib import Path
from types import SimpleNamespace
import math
import sys

import sage.all
from sage.libs.singular.function_factory import ff

ROOT = Path(__file__).resolve().parents[1]


def load_code():
    namespace = dict(vars(sage.all), ff=ff, math=math, sys=sys)
    for name in ("bapolar.py", "misc.py", "symmetry.py", "hyperplane.py",
                 "tensors.py", "quiver_ip.py", "koszul.py"):
        path = ROOT / name
        exec(compile(path.read_text(), str(path), "exec"), namespace)
    return SimpleNamespace(**namespace), namespace


def determinant_tensor(code, n=3):
    T, dims, weights, xs = code.det(n)
    polarized, dimensions = code.tensor_polarize((T, dims))
    return (polarized, dimensions,
            sage.all.block_matrix([[weights] * n]),
            [sage.all.block_diagonal_matrix([x] * n) for x in xs])

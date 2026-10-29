"""Isolate Sage's interred wrapper in a disposable child process.

Run with ``sage -python audit/singular_repro.py --safe``.  ``--unsafe``
deliberately exercises a native memory bug; the supervisor remains alive and
reports the child status.  This script does not import the bapolar sources.
"""
import argparse
from pathlib import Path
import resource
import subprocess
import sys


def worker(args):
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    from sage.all import PolynomialRing, QQ, TermOrder
    from sage.rings.polynomial.multi_polynomial_ideal_libsingular import interred_libsingular

    R = PolynomialRing(QQ, 'x,y,z',
                       order=TermOrder('wdegrevlex', (10, 10, 10)))
    x, y, z = R.gens()
    if args.case == 'zero':
        I = R.ideal([R.zero(), R.zero()])
    else:
        generators = [x*y+x*z, y*y]
        I = R.ideal([p*q for p in generators for q in generators])
    print('case:', args.case, 'entry:', args.entry,
          'method:', 'interred' if args.unsafe else 'std', flush=True)
    for i in range(args.repeat):
        # Printing also makes the uninitialized native value observable in the
        # affected build.  A crash is not guaranteed for every call layout.
        print('iteration', i, flush=True)
        if args.unsafe:
            if args.entry == 'public':
                basis = I.interreduced_basis()
            else:
                basis = interred_libsingular(I)
        else:
            # Reconstruct the ideal to avoid merely reading a cached result.
            basis = R.ideal(I.gens()).groebner_basis(algorithm='libsingular:std')
        assert R.ideal(basis) == I
    print('completed', args.repeat, 'iterations; ideal preserved', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--safe', action='store_true', help='use libsingular:std (default)')
    mode.add_argument('--unsafe', action='store_true', help='exercise the defective interred wrapper')
    parser.add_argument('--case', choices=('zero', 'square'), default='zero')
    parser.add_argument('--entry', choices=('direct', 'public'), default='direct')
    parser.add_argument('--repeat', type=int, default=100)
    parser.add_argument('--worker', action='store_true', help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error('--repeat must be positive')
    if args.worker:
        worker(args)
        return 0
    command = [sys.executable, str(Path(__file__).resolve()), '--worker',
               '--unsafe' if args.unsafe else '--safe', '--case', args.case,
               '--entry', args.entry, '--repeat', str(args.repeat)]
    try:
        result = subprocess.run(command, capture_output=True, text=True, timeout=45)
    except subprocess.TimeoutExpired as error:
        print('child timed out after 45 seconds', file=sys.stderr)
        if error.stdout:
            print(error.stdout.decode() if isinstance(error.stdout, bytes) else error.stdout)
        return 124
    print(result.stdout, end='')
    print(result.stderr, end='', file=sys.stderr)
    print('child return code:', result.returncode, flush=True)
    return result.returncode if result.returncode >= 0 else 128-result.returncode


if __name__ == '__main__':
    sys.exit(main())

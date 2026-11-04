# bapolar

SageMath code for weak border apolarity, with optional square tests and
combinatorial cuts. The core implementation is ordinary Python in
[`bapolar.py`](bapolar.py). Mathematical checks and research notes are in
[`audit/`](audit/).

The code certifies border-rank lower bounds by exhaustive exclusion. Its
correctness contract is that every admissible ideal extension remains
represented in the search: exhausting all branches with no candidates proves
nonexistence for the problem searched. For the unrestricted border-apolarity
problem at rank `r`, this proves border rank greater than `r`. Any false
exclusion is a correctness bug, including one caused by a cut, lost special
fiber, skipped branch, or solver integration. Errors and inconclusive solver
statuses must raise exceptions rather than produce an empty result.

[`design.tex`](design.tex) is a standalone account of the ideal-enumeration
problem, leading-pivot combinatorics and cuts, and algebraic family search.
It also explains frozen cores, optional square tests, and the limits of
finite-degree and check-only searches. Build its PDF through the document check:

```sh
nix build .#checks.x86_64-linux.documents -L
```

The result is `result/design.pdf`. TeX is supplied by this check; the default
development shell contains the tools for running the software.

## Development environment

The Nix flake supports **x86_64 Linux**. Enable Nix's `nix-command` and `flakes`
experimental features, then run from the repository root:

```sh
nix develop
sage
```

Inside Sage, load the interactive tools and run a small matrix multiplication
example:

```python
load("all.py")
ba = BorderApolarity(matrixmult_ti(2, 2, 2))
candidates = list(ba.get_ideals_for_tm(
    6, ((1, 1, 0),), ((2, 1, 0), (1, 2, 0))))
len(candidates)  # 0
```

Run Python scripts with **`sage -python`**, so they use Sage's interpreter and
its bundled PySCIPOpt and Z3 bindings.

The environment includes the C++ compiler and matching Singular headers for
the native multigraded Gröbner-basis extension, GNU Make, Frobby, SCIP, and Z3.
The native extension compiles on first use and is cached by Sage.

For direnv, the included `.envrc` uses the flake; run `direnv allow` after
reviewing it. The legacy `nix-shell` entry point delegates to the same locked
development shell.

## Defining a tensor and certifying a lower bound

In a Sage session started as above, write down the alternating tensor in
three three-dimensional factors and certify that its border rank is at least
5:

```python
load("all.py")
set_random_seed(0)

# Three blocks of primal tensor variables.
dims = (3, 3, 3)
a, b, c = get_defining_variables(QQ, dims) # Can also use finite fields, eg GF(32003)

# Define the tensor explicitly.
T = (a[0]*b[1]*c[2] - a[0]*b[2]*c[1]
   + a[1]*b[2]*c[0] - a[0]*b[0]*c[2]
   + a[2]*b[0]*c[1] - a[0]*b[1]*c[0])

# Heuristically select a large solvable subgroup of its stabilizer.
Tinfo = solvable_lie_algebra((T, dims))
print(Tinfo[2].rank(), len(Tinfo[3]))
# 4 3: torus dimension, number of raising directions

# The constructor checks that these symmetries stabilize T.
ba = BorderApolarity(Tinfo)

# Attempt border rank 4: find all I_110 satisfying the 210 and 120 tests
candidates = list(ba.get_ideals_for_tm(
    4,
    ((1, 1, 0),),
    ((2, 1, 0), (1, 2, 0)),
))

assert candidates == []
print("Certified: border rank(T) >= 5")
```

The symmetry helper computes the diagonal stabilizer torus and the
stabilizer's Lie weight spaces, then searches for a half-space containing
many raising directions. Here it selects a seven-dimensional solvable
subgroup (corresponding to the Borel of SL_3 x (C^*)^2). The constructor
converts this primal action to the dual action used on apolar ideals.

## Ideal families and parameter coordinates

Search routines yield ideals directly. A family is an ideal `J` in a ring
whose tensor variables come first and whose remaining variables are parameter
coordinates. `ba.get_ring(n)` supplies exactly `n` parameter coordinates, and
`ba.num_params(J)` derives their count from `J.ring()`. There is no separate
active-parameter counter.

The coordinate count includes parameters absent from the generators; it is
not the dimension of the parameter locus or of the set of distinct ideals.
For example:

```python
R = ba.get_ring(2)
t0, t1 = R.gens()[ba.nvars:]
J = R.ideal(t0**2)
assert ba.num_params(J) == 2
assert ba.family_dimension(J) == 1
```

Here the base has the nonreduced equation `t0**2 = 0` and a free coordinate
`t1`. Parameter equations remain part of `J`; computations do not invert
parameter coefficients and discard their zero fibers. Explicit simplification
can remove redundant coordinates when they are not needed as shared inputs.

Pass a starting family with `J=...` to `get_ideals_for_tm` or the staged search
routines. To join separately searched components, use
`ba.sum_ideals(Js, common_params=c)`: the first `c` parameter coordinates are
shared, and each input's remaining coordinates are renamed independently.
The shared prefix is a property of the join, not another parameter count
stored alongside each ideal.

This intentionally replaces the previous `(J, xi)` interface. Old tuple
inputs and outputs are removed; use `J`, `ba.num_params(J)`,
`IdealFamily(ba, J)`, and `square(ba, J, degrees)` instead. The complete API
migration and validation record are in
[`audit/PARAMETER_STATE.txt`](audit/PARAMETER_STATE.txt).

## Choosing the feasibility backend

Use the single `backend` option to select both the solver and flag-cut strategy:

| `backend` | Solver | Ordinary flag cuts |
| --- | --- | --- |
| `'z3'` | Exact Z3 | Generated before solving |
| `'scip_eager'` (default) | SCIP | Generated before solving |
| `'scip_lazy'` | SCIP | Added on demand through candidate callbacks |

Set the instance default with `BorderApolarity(Tinfo, backend='scip_lazy')`,
or override it for one search:

```python
candidates = list(ba.get_ideals_for_tm(
    4, ((1, 1, 0),), ((2, 1, 0), (1, 2, 0)), backend='z3'))
assert candidates == []  # Certifies border rank(T) >= 5 for the tensor above.
```

`full_search`, `full_search_by_deg`, and `search_by_sequence` also accept
the same three values. They inherit the instance's choice when
omitted, including the joins between separately searched components.
A per-call override does not change the instance default.

All three support frozen cores, square tests, and the integer dimension
variables introduced by `subspace_budget`. Square cuts are generated before
solving in all three modes. There is no separate public `cut_strategy` option.
Z3 uses incremental checks with exact integer coefficients; custom `modify_lp`
constraints for Z3 must have integral coefficients and bounds and integer
variables. Eager cut generation uses SCIP for LP redundancy checks with
either feasibility solver. Solver failures or an inconclusive Z3 result
raise an error.

Both SCIP modes automatically reuse feasible assignments and infeasible sets
of branch fixings across backtracking. Bound changes reach the native model
only when another solve is needed. Failed temporary pivot-group probes in
the algebraic fixed point also produce persistent constraints forbidding the
infeasible conjunction of fixings. These constraints include any required
branch context and remain valid after backtracking. Lazy clones share them.
Short clauses also enter SCIP's model; longer clauses stay in the bitmask
conflict pool to avoid the cost of dense linear rows.
Retained assignments are checked against newly learned cuts. The adapters
keep at most 128 assignments and 128 ordinary infeasible fixing sets per
model; eviction only causes extra solves. Learned probe constraints persist.
Z3 retains clauses from its native assumption cores after failed probes.
`audit/benchmark_incremental.py` compares this reuse with the same adapters
running without these caches; `audit/benchmark_conflicts.py` separately
compares conflict learning and bounded conflict minimization.

## Checks

Commands can run directly through the development environment:

```sh
nix develop --command make test       # regression suite
nix develop --command make audit      # paper replay and additional bounds
```

```sh
nix flake check -L
```

The flake checks run the regression suite and an interactive Sage smoke test,
and build the design PDF in isolated Nix builds. The document check owns its
TeX dependencies and is the only build path for `design.pdf`.
Tests use a fresh Sage cache, exercising native Cython compilation, SCIP
callbacks, and exact Z3 feasibility. The full paper replay remains an
explicit `make audit` command.

## Dependency pins

`flake.nix` tracks `nixos-unstable`; `flake.lock` records the tested revision
and its content hash. The current lock uses nixos-unstable as of 2026-10-27:

| Component | Pin |
| --- | --- |
| SageMath / its Python | 10.9 / 3.14.8 |
| Singular | Sage's matching 4.4.1 build |
| SCIP optimizer | 10.0.3, `scipopt-scip` from nixpkgs |
| SoPlex | 8.1.0, from nixpkgs |
| PaPILO | 3.0.1, from nixpkgs |
| PySCIPOpt | 6.3.0, built from the upstream Git tag |
| Frobby | 0.9.9, from nixpkgs |
| Z3 / its Python bindings | 5.1.0, from nixpkgs |

[`nix/solvers.nix`](nix/solvers.nix) selects the nixpkgs solver packages and
packages PySCIPOpt, which is absent from this nixpkgs revision. The binding
links against the same SCIP library as the command-line solver, and its
upstream test suite runs during the package build. The unrelated nixpkgs
package named `scip` is a code-indexing tool.

The update's callback and mixed-variable compatibility fixes, along with
the exact paper replay, are recorded in
[`audit/SOLVER_UPDATE.txt`](audit/SOLVER_UPDATE.txt).

PySCIPOpt and Z3 are installed into Sage's Python environment through Sage's
package override. The development shell sets `PYTHONPATH`
to the working directory for Sage's `load`/`attach` workflow and disables
user-site packages. Start it from the repository root.

To update nixpkgs, run `nix flake update nixpkgs`, then `nix flake check -L`,
and commit the updated `flake.lock`. The PySCIPOpt source version and
hash are maintained in `nix/solvers.nix`. Sage and Singular must move together:
the native extension uses Singular's internal interfaces. Include `flake.lock`
and any new Nix files in Git so a checkout contains the complete environment.

Nix command reference: [`nix develop`](https://nix.dev/manual/nix/stable/command-ref/new-cli/nix3-develop.html).

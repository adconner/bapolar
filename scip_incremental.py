"""SCIP feasibility reuse across binary branching and bound relaxation.

Native reoptimization cannot relax a feasible region. Instead retain checked
solutions and infeasible sets of fixings, and postpone native bound changes
until neither cache answers the query. The copied base model is immutable;
only binary pivot bounds and globally valid lazy cuts may change afterwards.
"""
from collections import OrderedDict
from copy import copy
from math import ceil, floor
from time import perf_counter

from pyscipopt import SCIP_PARAMEMPHASIS


def copy_binary_model(lp, *, pivot_names=None):
    """Match original pivot keys through SCIP's type-dependent copy ordering."""
    if pivot_names is None:
        source = lp.get_backend()
        names = {}
        for key in lp.default_variable().keys():
            entries = list(lp[key].dict().items())
            if len(entries) != 1 or entries[0][1] != 1:
                raise ValueError('expected a single binary MIP variable')
            index = entries[0][0]
            if not source.is_variable_binary(index):
                raise ValueError('SCIP feasibility requires binary pivot variables')
            names[key] = source.col_name(index)
    else:
        # A private plain snapshot has already passed through Sage's copy,
        # whose expressions can retain stale indices. Preserve the names
        # captured before that first copy rather than interpreting them again.
        names = dict(pivot_names)
        if names.keys() != lp.default_variable().keys():
            raise ValueError('snapshot pivot keys changed')
    result = copy(lp)
    model = result.get_backend()._get_model()
    model.freeTransform()
    model.setEmphasis(SCIP_PARAMEMPHASIS.FEASIBILITY)
    by_name = {}
    for variable in model.getVars(transformed=False):
        by_name.setdefault(variable.name, []).append(variable)
    variables = {}
    for key, name in names.items():
        if not name or len(by_name.get(name, ())) != 1:
            raise ValueError('pivot variables require unique nonempty SCIP names')
        variable = by_name[name][0]
        if variable.vtype() != 'BINARY':
            raise ValueError('SCIP feasibility requires binary pivot variables')
        variables[key] = variable
    return result, model, variables


class BinaryReuse:
    """Shared bound and answer cache for the eager and lazy SCIP adapters.

    Witnesses retain every original column, including integer/real auxiliaries.
    Only pivots have mutable bounds, so checking their projection suffices when
    the base model is fixed. Subclasses must check newly learned cuts before
    reusing a witness. An UNSAT entry is the *entire* set of fixed literals at
    a completed infeasible solve, never a heuristic explanation.
    """
    def _init_reuse(self, reuse=True, cache_size=128):
        self.reuse = bool(reuse)
        if cache_size < 1:
            raise ValueError('cache_size must be positive')
        self._cache_size = int(cache_size)
        self._keys = tuple(self.variables)
        self._variable_list = tuple(self.variables.values())
        self._positions = {key: i for i, key in enumerate(self._keys)}
        self._all_variables = tuple(self.model.getVars(transformed=False))
        self._lower = {key: ceil(variable.getLbOriginal())
                       for key, variable in self.variables.items()}
        self._upper = {key: floor(variable.getUbOriginal())
                       for key, variable in self.variables.items()}
        self._ones = sum(1 << i for i, key in enumerate(self._keys)
                         if self._lower[key] >= 1)
        self._zeros = sum(1 << i for i, key in enumerate(self._keys)
                          if self._upper[key] <= 0)
        self._dirty = set()
        self._witnesses = OrderedDict()
        self._conflicts = OrderedDict()
        self._answer_bits = None

    def _count(self, key, value=1):
        self.statistics[key] = self.statistics.get(key, 0)+value

    def get_min(self, key):
        return self._lower[key]

    def get_max(self, key):
        return self._upper[key]

    def _set_bound(self, key, value, lower):
        self._raise_error()
        if value not in (0, 1):
            raise ValueError('binary bound required')
        value = int(value)
        bounds = self._lower if lower else self._upper
        if bounds[key] == value:
            return
        bounds[key] = value
        mask = 1 << self._positions[key]
        if lower:
            self._ones = (self._ones | mask) if value else (self._ones & ~mask)
        else:
            self._zeros = (self._zeros & ~mask) if value else (self._zeros | mask)
        self._dirty.add(key)
        if not self.reuse:
            self._sync_bounds()

    def set_min(self, key, value):
        self._set_bound(key, value, True)

    def set_max(self, key, value):
        self._set_bound(key, value, False)

    def _sync_bounds(self):
        self.make_modifiable()
        # Relax first, then tighten. A deferred 0->1 fixing must not briefly
        # ask SCIP to maintain the impossible interval [1,0].
        for key in self._dirty:
            variable = self.variables[key]
            if self._lower[key] < variable.getLbOriginal():
                self.model.chgVarLb(variable, self._lower[key])
            if self._upper[key] > variable.getUbOriginal():
                self.model.chgVarUb(variable, self._upper[key])
        for key in self._dirty:
            variable = self.variables[key]
            if self._lower[key] > variable.getLbOriginal():
                self.model.chgVarLb(variable, self._lower[key])
            if self._upper[key] < variable.getUbOriginal():
                self.model.chgVarUb(variable, self._upper[key])
        self._dirty.clear()

    def _valid_witness(self, witness):
        return True

    def _cached_answer(self):
        if self._ones & self._zeros:
            self._count('contradictory_bounds')
            return False
        if not self.reuse:
            return None
        for ones, zeros in reversed(self._conflicts):
            if ones & self._ones == ones and zeros & self._zeros == zeros:
                self._count('conflict_hits')
                self._count('reused_solves')
                return False
        # Most recent witnesses usually fit the next DFS query. Bound checks
        # are two integer bit operations, independent of the column count.
        for bits in reversed(tuple(self._witnesses)):
            if bits & self._ones != self._ones or bits & self._zeros:
                continue
            witness = self._witnesses[bits]
            if not self._valid_witness(witness):
                del self._witnesses[bits]
                continue  # A failed witness cannot certify infeasibility.
            self._witnesses.move_to_end(bits)
            self._answer_bits = bits
            self._count('witness_hits')
            self._count('reused_solves')
            return True
        return None

    def _remember_solution(self, bits):
        if bits & self._ones != self._ones or bits & self._zeros:
            raise RuntimeError('SCIP returned a solution outside the requested bounds')
        self._answer_bits = bits
        if self.reuse:
            solution = self.model.getBestSol()
            values = tuple(self.model.getSolVal(solution, variable)
                           for variable in self._all_variables)
            self._witnesses[bits] = [bits, values, 0]
            self._witnesses.move_to_end(bits)
            if len(self._witnesses) > self._cache_size:
                self._witnesses.popitem(last=False)

    def _remember_infeasible(self):
        if self.reuse:
            explanation = self._ones, self._zeros
            self._conflicts[explanation] = None
            self._conflicts.move_to_end(explanation)
            if len(self._conflicts) > self._cache_size:
                self._conflicts.popitem(last=False)

    def extend(self):
        if self.feasible():
            return [(key, (self._answer_bits >> i) & 1)
                    for i, key in enumerate(self._keys)]


class SCIPBinaryProgram(BinaryReuse):
    """Incremental feasibility for a fixed Sage SCIP model and binary pivots."""
    def __init__(self, lp, statistics=None, *, reuse=True, cache_size=128):
        self.lp, self.model, self.variables = copy_binary_model(lp)
        self.statistics = {} if statistics is None else statistics
        self.has_solution = False
        self._init_reuse(reuse, cache_size)

    def _raise_error(self):
        pass

    def make_modifiable(self):
        if self.has_solution:
            self.model.freeTransform()
            self._count('transform_resets')
            self.has_solution = False

    def feasible(self):
        answer = self._cached_answer()
        if answer is not None:
            return answer
        self._sync_bounds()
        self.has_solution = True
        self._count('solves')
        start = perf_counter()
        try:
            self.model.optimize()
        finally:
            self._count('solve_seconds', perf_counter()-start)
        self._count('nodes', self.model.getNNodes())
        status = str(self.model.getStatus())
        if status == 'infeasible':
            self._remember_infeasible()
            return False
        if status != 'optimal':
            raise RuntimeError('SCIP did not decide feasibility: '+status)
        solution = self.model.getBestSol()
        tolerance = self.model.feastol()
        bits = 0
        for i, variable in enumerate(self._variable_list):
            value = self.model.getSolVal(solution, variable)
            if abs(value-1) <= tolerance:
                bits |= 1 << i
            elif abs(value) <= tolerance:
                continue
            else:
                raise RuntimeError('SCIP accepted a nonbinary pivot solution')
        self._remember_solution(bits)
        return True

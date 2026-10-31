"""SCIP feasibility reuse across binary branching and bound relaxation.

Native reoptimization cannot relax a feasible region. Instead retain checked
solutions and infeasible sets of fixings, and postpone native bound changes
until neither cache answers the query. The copied base model is immutable;
only binary pivot bounds and globally valid lazy cuts may change afterwards.
"""
from collections import OrderedDict
from copy import copy
from dataclasses import dataclass
from math import ceil, floor
from time import perf_counter

from pyscipopt import SCIP_PARAMEMPHASIS, quicksum


@dataclass(slots=True)
class _Witness:
    bits: int
    values: tuple
    cut_count: int = 0
    nogood_count: int = 0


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
    reusing a witness. Conflicts are proved sets of fixed literals: either a
    complete infeasible query or a subset checked by additional solves.
    """
    def _init_reuse(self, reuse=True, cache_size=128, *, conflict_policy='probe',
                    conflict_budget=8, conflict_row_limit=32, nogood_pool=None):
        self.reuse = bool(reuse)
        if cache_size < 1:
            raise ValueError('cache_size must be positive')
        self._cache_size = int(cache_size)
        if conflict_policy not in ('none', 'cache', 'probe', 'minimize'):
            raise ValueError('unknown conflict policy: '+str(conflict_policy))
        if int(conflict_budget) != conflict_budget or conflict_budget < 0:
            raise ValueError('conflict_budget must be a nonnegative integer')
        self.conflict_policy = conflict_policy
        self.conflict_budget = int(conflict_budget)
        if conflict_row_limit is not None:
            if int(conflict_row_limit) != conflict_row_limit or conflict_row_limit < 0:
                raise ValueError('conflict_row_limit must be a nonnegative integer or None')
            conflict_row_limit = int(conflict_row_limit)
        self.conflict_row_limit = conflict_row_limit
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
        self._last_conflict = None
        # Clones share append-only, globally valid clauses. Values remember
        # the original query for measuring generalization across branches.
        self._nogood_pool = {} if nogood_pool is None else nogood_pool
        self._nogoods = []
        self._known_nogoods = set()
        self._installed_nogoods = set()
        self._processed_nogood_count = 0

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

    def _restore_fixings(self, ones, zeros):
        """Restore logical bounds even when a callback left a sticky error."""
        changed = (self._ones ^ ones) | (self._zeros ^ zeros)
        while changed:
            bit = changed & -changed
            key = self._keys[bit.bit_length()-1]
            self._lower[key] = int(bool(ones & bit))
            self._upper[key] = int(not (zeros & bit))
            self._dirty.add(key)
            changed ^= bit
        self._ones, self._zeros = ones, zeros

    def _sync_nogoods(self):
        if len(self._known_nogoods) != len(self._nogood_pool):
            for core in self._nogood_pool:
                if core not in self._known_nogoods:
                    self._nogoods.append(core)
                    self._known_nogoods.add(core)

    def _persist_nogoods(self):
        self._sync_nogoods()
        for ones, zeros in self._nogoods[self._processed_nogood_count:]:
            core = ones, zeros
            # Dense no-goods are weak propagation rows and costly to rebuild
            # at every bound reset. Retain them as exact bitmask conflicts;
            # only short clauses additionally enter the native linear model.
            if (self.conflict_row_limit is not None and
                    (ones | zeros).bit_count() > self.conflict_row_limit):
                self._count('nogood_rows_skipped')
                continue
            terms = []
            literals = ones | zeros
            while literals:
                bit = literals & -literals
                terms.append((1 if ones & bit else -1)*
                             self._variable_list[bit.bit_length()-1])
                literals ^= bit
            self.model.addCons(quicksum(terms) <= ones.bit_count()-1,
                               local=False, dynamic=False, removable=False)
            self._installed_nogoods.add(core)
            self._count('nogoods_installed')
        self._processed_nogood_count = len(self._nogoods)

    def _nogood_violation(self, bits, first=0):
        self._sync_nogoods()
        return any(bits & ones == ones and not bits & zeros
                   for ones, zeros in self._nogoods[first:])

    def _valid_witness(self, witness):
        if self._nogood_violation(witness.bits, witness.nogood_count):
            self._count('nogood_witness_rejections')
            return False
        witness.nogood_count = len(self._nogoods)
        return True

    def _cached_answer(self):
        self._last_conflict = None
        if self._ones & self._zeros:
            self._count('contradictory_bounds')
            return False
        if not self.reuse:
            return None
        self._sync_nogoods()
        for core in reversed(self._nogoods):
            ones, zeros = core
            if ones & self._ones == ones and zeros & self._zeros == zeros:
                self._last_conflict = core
                self._count('nogood_hits')
                raw_ones, raw_zeros = self._nogood_pool[core]
                if raw_ones & self._ones != raw_ones or raw_zeros & self._zeros != raw_zeros:
                    self._count('nogood_generalized_hits')
                if raw_ones & self._zeros or raw_zeros & self._ones:
                    self._count('nogood_cross_branch_hits')
                self._count('reused_solves')
                return False
        for ones, zeros in reversed(self._conflicts):
            if ones & self._ones == ones and zeros & self._zeros == zeros:
                self._last_conflict = ones, zeros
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
        if self._nogood_violation(bits):
            raise RuntimeError('SCIP returned a solution violating a learned conflict')
        self._answer_bits = bits
        if self.reuse:
            solution = self.model.getBestSol()
            values = tuple(self.model.getSolVal(solution, variable)
                           for variable in self._all_variables)
            self._witnesses[bits] = _Witness(bits, values, nogood_count=len(self._nogoods))
            self._witnesses.move_to_end(bits)
            if len(self._witnesses) > self._cache_size:
                self._witnesses.popitem(last=False)

    def _remember_infeasible(self):
        self._last_conflict = self._ones, self._zeros
        if self.reuse and self.conflict_policy != 'none':
            explanation = self._last_conflict
            self._conflicts[explanation] = None
            self._conflicts.move_to_end(explanation)
            if len(self._conflicts) > self._cache_size:
                self._conflicts.popitem(last=False)

    def _learn_nogood(self, core, raw):
        ones, zeros = core
        if ones & zeros:
            return  # Contradictory assumptions only give a tautology.
        for old_ones, old_zeros in self._nogood_pool:
            if ones & old_ones == old_ones and zeros & old_zeros == old_zeros:
                self._count('nogood_subsumed')
                return
        self._nogood_pool[core] = raw
        self._count('nogoods_learned')
        self._count('nogood_literals_raw', (raw[0] | raw[1]).bit_count())
        self._count('nogood_literals', (ones | zeros).bit_count())

    def _minimize_conflict(self, core, probe_bits):
        """Bounded chunk deletion; adopt only definitely infeasible subsets.

        First try discarding all ambient branch fixings. Split failed blocks
        to remove many irrelevant literals with a small number of solves.
        A budget is a number of feasibility queries, not a time limit or a
        promise of an inclusion-minimal core.
        """
        start = perf_counter()
        solves = self.statistics.get('solves', 0)
        self._count('minimization_calls')
        original_size = (core[0] | core[1]).bit_count()
        groups = [(core[0] | core[1]) & ~probe_bits,
                  (core[0] | core[1]) & probe_bits]
        checks = 0
        try:
            while groups and checks < self.conflict_budget:
                group = groups.pop(0) & (core[0] | core[1])
                if not group:
                    continue
                trial = core[0] & ~group, core[1] & ~group
                self._restore_fixings(*trial)
                checks += 1
                self._count('minimization_checks')
                if not self.feasible():
                    core = self._last_conflict if self._last_conflict is not None else trial
                elif group.bit_count() > 1:
                    half = 0
                    remaining = group
                    for _ in range(group.bit_count()//2):
                        bit = remaining & -remaining
                        half |= bit
                        remaining ^= bit
                    groups.extend((half, remaining))
            if any(group & (core[0] | core[1]) for group in groups):
                self._count('minimization_budget_exhausted')
            self._count('minimization_literals_removed',
                        original_size-(core[0] | core[1]).bit_count())
            return core
        finally:
            self._count('minimization_solves', self.statistics.get('solves', 0)-solves)
            self._count('minimization_seconds', perf_counter()-start)

    def probe_ones(self, keys):
        """Test temporary positive pivots and retain their proven conflict.

        Learning never fixes pivots in the outer chart: a pivot forced by a
        clause must still get its polynomial row when DFS selects it.
        """
        self._raise_error()
        keys = tuple(dict.fromkeys(keys))
        probe_bits = sum(1 << self._positions[key] for key in keys)
        original = self._ones, self._zeros
        self._count('probe_calls')
        try:
            for key in keys:
                self.set_min(key, 1)
            answer = self.feasible()
            if not answer:
                self._count('probe_unsat')
                raw = self._ones, self._zeros
                if self.conflict_policy in ('probe', 'minimize') and not raw[0] & raw[1]:
                    core = self._last_conflict if self._last_conflict is not None else raw
                    if self.conflict_policy == 'minimize' and core not in self._nogood_pool:
                        core = self._minimize_conflict(core, probe_bits & ~original[0])
                    self._learn_nogood(core, raw)
            return answer
        finally:
            self._restore_fixings(*original)

    def extend(self):
        if self.feasible():
            return [(key, (self._answer_bits >> i) & 1)
                    for i, key in enumerate(self._keys)]


class SCIPBinaryProgram(BinaryReuse):
    """Incremental feasibility for a fixed Sage SCIP model and binary pivots."""
    def __init__(self, lp, statistics=None, *, reuse=True, cache_size=128,
                 conflict_policy='probe', conflict_budget=8, conflict_row_limit=32):
        self.lp, self.model, self.variables = copy_binary_model(lp)
        self.statistics = {} if statistics is None else statistics
        self.has_solution = False
        self._init_reuse(reuse, cache_size, conflict_policy=conflict_policy,
                         conflict_budget=conflict_budget, conflict_row_limit=conflict_row_limit)

    def _raise_error(self):
        pass

    def make_modifiable(self):
        if self.has_solution:
            self.model.freeTransform()
            self._count('transform_resets')
            self.has_solution = False
        self._persist_nogoods()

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

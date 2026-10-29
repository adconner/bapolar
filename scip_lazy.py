"""SCIP feasibility with globally valid integer cuts generated on demand.

Attach a fresh Python constraint handler after copying the plain Sage model.
PySCIPOpt 6.3 does not implement copying Python constraint handlers/constraints;
use ``clone()`` here instead of copying an already instrumented SCIP model.
"""
from copy import copy
from functools import reduce
from math import gcd
from time import perf_counter
import weakref

from pyscipopt import Conshdlr, SCIP_PARAMEMPHASIS, SCIP_RESULT, quicksum


class _FlagHandler(Conshdlr):
    def __init__(self, owner):
        # SCIP holds the handler alive through a native reference. A strong
        # owner reference here would keep the entire model alive indefinitely.
        self.owner = weakref.proxy(owner)
        self.installed = set()

    def _fail(self, error):
        # PySCIPOpt's C callbacks are noexcept: letting Python exceptions
        # escape can lose the error. Preserve it and reject the solve outside
        # optimize(), regardless of the status SCIP happens to report.
        try:
            if self.owner.error is None:
                self.owner.error = error
        except ReferenceError:
            return  # Destruction can outlive the Python model/owner proxies.
        try:
            self.model.interruptSolve()
        except Exception:
            pass  # Some initialization stages cannot be interrupted yet.

    def constrans(self, sourceconstraint):
        try:
            target = self.model.createCons(self, sourceconstraint.name+'_t',
                                           initial=False, separate=False,
                                           propagate=False)
            # freeTransform() invalidates Python's transformed-variable
            # wrappers before SCIP calls conslock() to remove their locks.
            # Retain original variables: SCIP follows their live transforms.
            target.data = {'vars': sourceconstraint.data['vars']}
            return {'targetcons': target}
        except BaseException as error:
            self._fail(error)
            return {}

    def consinit(self, constraints):
        self.installed = set(self.owner._installed)

    def conslock(self, constraint, locktype, nlockspos, nlocksneg):
        try:
            # An oracle can use either sign for any variable. Both rounding
            # directions must be locked, including before a cut is discovered.
            count = nlockspos+nlocksneg
            for variable in constraint.data['vars']:
                self.model.addVarLocksType(variable, locktype, count, count)
        except ReferenceError:
            # SCIP removes locks while freeing the problem. PySCIPOpt's model
            # proxy is already dead in this teardown path; there is no model
            # left to update or solve to report an error to.
            return
        except BaseException as error:
            self._fail(error)

    def conscheck(self, constraints, solution, checkintegrality, checklprows,
                  printreason, completely):
        start = perf_counter()
        self.owner._count('checks')
        try:
            if self.owner.error is not None:
                self.model.interruptSolve()
                return {'result': SCIP_RESULT.INFEASIBLE}
            bits = self.owner._candidate_bits(solution)
            violated = bits is not None and self.owner._violations(bits)
            # This callback only checks/enqueues; it never adds constraints.
            return {'result': SCIP_RESULT.INFEASIBLE if violated
                    else SCIP_RESULT.FEASIBLE}
        except BaseException as error:
            self._fail(error)
            return {'result': SCIP_RESULT.INFEASIBLE}
        finally:
            self.owner._count('callback_seconds', perf_counter()-start)

    def _enforce(self):
        start = perf_counter()
        self.owner._count('enforcements')
        try:
            if self.owner.error is not None:
                self.model.interruptSolve()
                return {'result': SCIP_RESULT.INFEASIBLE}
            bits = self.owner._candidate_bits()
            violated = bits is not None and self.owner._violations(bits)
            added = 0
            # Include cuts found while checking heuristic solutions, even if
            # those cuts do not violate this particular LP/pseudo solution.
            for spec, (coefficients, rhs) in list(self.owner.cut_pool.items()):
                if spec not in self.installed:
                    self.owner._add_linear_cut(coefficients, rhs)
                    self.installed.add(spec)
                    added += 1
            self.owner._count('cuts_added', added)
            if added:
                return {'result': SCIP_RESULT.CONSADDED}
            if violated:
                raise RuntimeError('SCIP violated an already installed integer cut')
            return {'result': SCIP_RESULT.FEASIBLE}
        except BaseException as error:
            self._fail(error)
            return {'result': SCIP_RESULT.INFEASIBLE}
        finally:
            self.owner._count('callback_seconds', perf_counter()-start)

    def consenfolp(self, constraints, nusefulconss, solinfeasible):
        return self._enforce()

    def consenfops(self, constraints, nusefulconss, solinfeasible, objinfeasible):
        return self._enforce()


class LazyBinaryProgram:
    """BinaryProgram interface with a lazy globally valid cut oracle.

    ``separator(values)`` returns pairs ``(coefficient_dict, integer_rhs)``
    representing violated inequalities ``sum(coef[k]*x[k]) <= rhs``. Every
    emitted inequality must be valid independently of temporary variable
    bounds. Keys are the original Sage MIP variable keys.

    ``use_callback=False`` runs the same oracle in an outer solve/cut/resolve
    loop, allowing a comparison of callback overhead with the same cuts.
    ``cut_pool`` may be shared only between clones of the same plain model.
    """
    def __init__(self, lp, separator, statistics=None, *, use_callback=True,
                 cut_pool=None):
        self._base_lp = lp
        source_backend = lp.get_backend()
        pivot_names = {}
        for key in lp.default_variable().keys():
            entries = list(lp[key].dict().items())
            if len(entries) != 1 or entries[0][1] != 1:
                raise ValueError('expected a single binary MIP variable')
            index = entries[0][0]
            if not source_backend.is_variable_binary(index):
                raise ValueError('lazy flag feasibility requires binary variables')
            pivot_names[key] = source_backend.col_name(index)
        self.lp = copy(lp)
        backend = self.lp.get_backend()
        self.model = backend._get_model()
        self.model.freeTransform()
        self.model.setEmphasis(SCIP_PARAMEMPHASIS.FEASIBILITY)
        # SCIP groups copied columns by variable type and renumbers them.
        # Sage's SCIPBackend.__copy__ retains the old MIP expressions while
        # replacing its column list with that new order. Match unique original
        # names and use the resulting native variables for every bound/value
        # operation; self.lp retains ownership and the original pivot keys.
        variables = {}
        for variable in self.model.getVars(transformed=False):
            variables.setdefault(variable.name, []).append(variable)
        self.variables = {}
        for key, name in pivot_names.items():
            if not name or len(variables.get(name, ())) != 1:
                raise ValueError('lazy pivot variables require unique nonempty SCIP names')
            variable = variables[name][0]
            if variable.vtype() != 'BINARY':
                raise ValueError('lazy flag feasibility requires binary variables')
            self.variables[key] = variable
        self._keys = tuple(self.variables)
        self._variable_list = tuple(self.variables.values())
        self._positions = {key: i for i, key in enumerate(self._keys)}
        self.separator = separator
        self.statistics = {} if statistics is None else statistics
        self.cut_pool = {} if cut_pool is None else cut_pool
        self._installed = set()
        self._candidate_cache = {}
        self._bit_cuts = []
        self._compiled_specs = set()
        self.use_callback = bool(use_callback)
        self.error = None
        self.has_solution = False
        self._last_feasible = None
        self._checked_cut_count = 0
        self.psol = set()
        self.handler = None
        if self.use_callback:
            self.handler = _FlagHandler(self)
            self.model.includeConshdlr(self.handler, 'bapolar_flags',
                                      'globally valid flag inequalities',
                                      enfopriority=-10, chckpriority=-10,
                                      needscons=True)
            constraint = self.model.createCons(self.handler, 'flag_oracle',
                                                initial=False, separate=False,
                                                propagate=False)
            constraint.data = {'vars': list(self.variables.values())}
            self.model.addPyCons(constraint)
            self._raise_error()

    def _count(self, key, value=1):
        self.statistics[key] = self.statistics.get(key, 0)+value

    def _raise_error(self):
        if self.error is not None:
            raise self.error

    def _candidate_bits(self, solution=None):
        """Read a solution once, without hashing Sage monomial keys."""
        start = perf_counter()
        get_value = self.model.getSolVal
        tolerance = self.model.feastol()
        bits = 0
        try:
            for i, variable in enumerate(self._variable_list):
                value = get_value(solution, variable)
                # Binary values use SCIP's absolute feasibility tolerance.
                if abs(value) <= tolerance:
                    continue
                if abs(value-1) <= tolerance:
                    bits |= 1 << i
                elif self.model.isFeasIntegral(value):
                    raise RuntimeError('SCIP returned a nonbinary value')
                else:
                    self._count('fractional_checks')
                    return None
            return bits
        finally:
            self._count('getvalues_seconds', perf_counter()-start)

    def _dict_from_bits(self, bits):
        return {key: (bits >> i) & 1 for i, key in enumerate(self._keys)}

    def _values(self, solution=None):
        bits = self._candidate_bits(solution)
        return None if bits is None else self._dict_from_bits(bits)

    def _normalize(self, coefficients, rhs):
        coefficients = dict(coefficients)
        if any(int(value) != value for value in coefficients.values()) or int(rhs) != rhs:
            raise ValueError('the flag separator must return integer cuts')
        if any(key not in self.variables for key in coefficients):
            raise KeyError('the flag separator used an unknown variable')
        coefficients = {key: int(value) for key, value in coefficients.items() if value}
        rhs = int(rhs)
        divisor = reduce(gcd, [abs(value) for value in coefficients.values()]+[abs(rhs)])
        if divisor > 1:
            coefficients = {key: value//divisor for key, value in coefficients.items()}
            rhs //= divisor
        if any(abs(value) > 2**53 for value in list(coefficients.values())+[rhs]):
            raise ValueError('cut coefficients exceed exact binary64 integers')
        return (frozenset(coefficients.items()), rhs), coefficients, rhs

    @staticmethod
    def _violates(coefficients, rhs, values):
        return sum(value*values[key] for key, value in coefficients.items()) > rhs

    def _sync_bit_cuts(self):
        if len(self._compiled_specs) == len(self.cut_pool):
            return
        for spec, (coefficients, rhs) in self.cut_pool.items():
            if spec in self._compiled_specs:
                continue
            masks = {}
            for key, coefficient in coefficients.items():
                masks[coefficient] = masks.get(coefficient, 0) | (1 << self._positions[key])
            positive, negative = masks.pop(1, 0), masks.pop(-1, 0)
            self._bit_cuts.append((spec, positive, negative, tuple(masks.items()), rhs))
            self._compiled_specs.add(spec)

    def _known_violation(self, bits, first=0):
        """Evaluate integer cuts exactly with bit counts, stopping at one cut."""
        start = perf_counter()
        try:
            self._sync_bit_cuts()
            for i in range(first, len(self._bit_cuts)):
                spec, positive, negative, weighted, rhs = self._bit_cuts[i]
                value = (bits & positive).bit_count()-(bits & negative).bit_count()
                for coefficient, mask in weighted:
                    value += coefficient*(bits & mask).bit_count()
                if value > rhs:
                    return spec
            return None
        finally:
            self._count('known_cut_seconds', perf_counter()-start)

    def _violations(self, bits):
        # A cut pool only grows. A cached candidate needs testing only against
        # the newly learned suffix, using the same immutable variable indices.
        checked = self._candidate_cache.get(bits)
        if checked is not None and checked == len(self.cut_pool):
            self._count('cache_hits')
            return []
        known = self._known_violation(bits, 0 if checked is None else checked)
        if known is not None:
            return [known]
        if checked is not None:
            self._candidate_cache[bits] = len(self.cut_pool)
            self._count('cache_hits')
            return []
        values = self._dict_from_bits(bits)
        start = perf_counter()
        self._count('oracle_calls')
        found = []
        try:
            for coefficients, rhs in self.separator(values):
                spec, coefficients, rhs = self._normalize(coefficients, rhs)
                if not self._violates(coefficients, rhs, values):
                    raise ValueError('the flag separator returned an unviolated cut')
                if spec not in self.cut_pool:
                    self.cut_pool[spec] = coefficients, rhs
                    self._count('cuts_found')
                found.append(spec)
        finally:
            self._count('oracle_seconds', perf_counter()-start)
        if not found:
            self._candidate_cache[bits] = len(self.cut_pool)
        return found

    def _add_linear_cut(self, coefficients, rhs):
        self.model.addCons(quicksum(value*self.variables[key]
                                   for key, value in coefficients.items()) <= rhs,
                           local=False, dynamic=False, removable=False)

    def make_modifiable(self):
        self._raise_error()
        if self.has_solution:
            self.model.freeTransform()
            self.has_solution = False
            self._last_feasible = None
        # Enforcement additions belong to the transformed problem and vanish
        # at freeTransform. Persist their specifications in the original model
        # before changing a bound or starting another solve.
        for spec, (coefficients, rhs) in list(self.cut_pool.items()):
            if spec not in self._installed:
                self._add_linear_cut(coefficients, rhs)
                self._installed.add(spec)
                self._count('cuts_persisted')

    def get_min(self, key):
        return int(self.variables[key].getLbOriginal())

    def get_max(self, key):
        return int(self.variables[key].getUbOriginal())

    def set_min(self, key, value):
        self.make_modifiable()
        value = int(value)
        if value not in (0, 1):
            raise ValueError('binary bound required')
        self.model.chgVarLb(self.variables[key], value)
        self.psol.discard((key, 1))
        if value == 1:
            self.psol.add((key, 1))

    def set_max(self, key, value):
        self.make_modifiable()
        value = int(value)
        if value not in (0, 1):
            raise ValueError('binary bound required')
        self.model.chgVarUb(self.variables[key], value)
        self.psol.discard((key, 0))
        if value == 0:
            self.psol.add((key, 0))

    def feasible(self):
        self._raise_error()
        if self.has_solution and self._last_feasible is not None:
            if not self._last_feasible:
                self._count('reused_solves')
                return False
            if len(self.cut_pool) == self._checked_cut_count:
                self._count('reused_solves')
                return True
            # Another clone may have discovered additional globally valid
            # cuts. Retain the witness only if it satisfies that shared pool.
            bits = self._candidate_bits(self.model.getBestSol())
            if bits is not None and self._known_violation(bits) is None:
                self._checked_cut_count = len(self.cut_pool)
                self._count('reused_solves')
                return True
        while True:
            self.make_modifiable()
            self.has_solution = True
            start = perf_counter()
            self._count('solves')
            try:
                self.model.optimize()
            except BaseException:
                self._raise_error()
                raise
            finally:
                self._count('solve_seconds', perf_counter()-start)
            self._raise_error()
            self._count('nodes', self.model.getNNodes())
            status = str(self.model.getStatus())
            if status == 'infeasible':
                self._last_feasible = False
                return False
            if status != 'optimal':
                raise RuntimeError('SCIP did not decide feasibility: '+status)
            bits = self._candidate_bits(self.model.getBestSol())
            if bits is None:
                raise RuntimeError('SCIP accepted a fractional binary solution')
            violated = self._violations(bits)
            if not violated:
                self._last_feasible = True
                self._checked_cut_count = len(self.cut_pool)
                return True
            if self.use_callback:
                raise RuntimeError('SCIP accepted a solution rejected by the flag oracle')
            if all(spec in self._installed for spec in violated):
                raise RuntimeError('SCIP violated an already persisted integer cut')
            # In outer-loop mode the next iteration persists the discovered
            # cuts into the original model and solves again.

    def extend(self):
        if self.feasible():
            return list(self._values(self.model.getBestSol()).items())

    def clone(self, statistics=None):
        """Clone the plain model, bounds and cut pool; attach a fresh handler."""
        result = type(self)(self._base_lp, self.separator, statistics,
                            use_callback=self.use_callback, cut_pool=self.cut_pool)
        for key in self.variables:
            result.set_min(key, self.get_min(key))
            result.set_max(key, self.get_max(key))
        return result

    def __copy__(self):
        return self.clone()

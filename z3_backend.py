"""Incremental exact Z3 feasibility for binary pivots and integer auxiliaries."""
import z3


class Z3BinaryProgram:
    checks = 0
    unsat_checks = 0

    def __init__(self, lp):
        self.lp = lp
        self.keys = list(lp.default_variable().keys())
        self.variables = {}
        by_index = {}
        backend = lp.get_backend()
        self.lower = {}
        self.upper = {}
        for key in self.keys:
            entries = list(lp[key].dict().items())
            if len(entries) != 1 or entries[0][1] != 1:
                raise ValueError('expected a single binary variable')
            index = entries[0][0]
            if not backend.is_variable_binary(index):
                raise ValueError('expected binary pivot variables')
            self.variables[key] = by_index[index] = z3.Bool('x%d' % index)
            self.lower[key] = int(lp.get_min(lp[key]))
            self.upper[key] = int(lp.get_max(lp[key]))
        self.solver = z3.Solver()
        self.statistics = dict(probe_calls=0, probe_unsat=0,
                               nogoods_learned=0, nogood_literals=0)
        self._nogoods = set()
        # Auxiliary dimensions live in a separate MIP variable family. Keep
        # them out of the pivot interface, but include every column exactly.
        for index in range(backend.ncols()):
            if index in by_index:
                continue
            if backend.is_variable_binary(index):
                by_index[index] = z3.Bool('x%d' % index)
            elif backend.is_variable_integer(index):
                by_index[index] = z3.Int('d%d' % index)
            else:
                raise ValueError('the Z3 backend requires integer variables')
            variable = by_index[index]
            value = z3.If(variable, 1, 0) if z3.is_bool(variable) else variable
            for bound, lower_bound in ((backend.variable_lower_bound(index), True),
                                       (backend.variable_upper_bound(index), False)):
                if bound is not None:
                    if int(bound) != bound:
                        raise ValueError('nonintegral auxiliary bound')
                    self.solver.add(value >= int(bound) if lower_bound else value <= int(bound))
        for lo, (indices, coefficients), hi in lp.constraints():
            if any(int(c) != c for c in coefficients):
                raise ValueError('nonintegral Boolean constraint')
            terms = [(by_index[i], int(c)) for i, c in zip(indices, coefficients)]
            boolean = all(z3.is_bool(variable) for variable, _ in terms)
            if not boolean:
                total = z3.Sum([coefficient*(z3.If(variable, 1, 0)
                                             if z3.is_bool(variable) else variable)
                                for variable, coefficient in terms])
            if lo is not None:
                if int(lo) != lo:
                    raise ValueError('nonintegral lower bound')
                self.solver.add((z3.PbGe(terms, int(lo)) if terms else z3.BoolVal(0 >= lo))
                                if boolean else total >= int(lo))
            if hi is not None:
                if int(hi) != hi:
                    raise ValueError('nonintegral upper bound')
                self.solver.add((z3.PbLe(terms, int(hi)) if terms else z3.BoolVal(0 <= hi))
                                if boolean else total <= int(hi))

    def get_min(self, key):
        return self.lower[key]

    def get_max(self, key):
        return self.upper[key]

    def set_min(self, key, value):
        assert (value == 1 and self.lower[key] == 0 and self.upper[key] == 1) or (value == 0 and self.lower[key] == 1)
        self.lower[key] = int(value)

    def set_max(self, key, value):
        assert (value == 0 and self.upper[key] == 1 and self.lower[key] == 0) or (value == 1 and self.upper[key] == 0)
        self.upper[key] = int(value)

    def feasible(self):
        assumptions = []
        for key, variable in self.variables.items():
            if self.lower[key] == 1:
                assumptions.append(variable)
            if self.upper[key] == 0:
                assumptions.append(z3.Not(variable))
        type(self).checks += 1
        result = self.solver.check(*assumptions)
        if result == z3.unknown:
            raise RuntimeError('Z3 returned unknown: ' + self.solver.reason_unknown())
        if result == z3.unsat:
            type(self).unsat_checks += 1
            return False
        return True

    def probe_ones(self, keys):
        """Test temporary one-fixings and retain a globally valid core clause.

        The core includes any required current-context literals, not just the
        requested temporary ones. Negating the entire core therefore remains
        valid after arbitrary bound relaxation and backtracking. No clause is
        learned from an unknown result or an exception.
        """
        keys = tuple(dict.fromkeys(keys))
        for key in keys:
            if key not in self.variables:
                raise KeyError(key)
        previous = {key: self.lower[key] for key in keys}
        self.statistics['probe_calls'] += 1
        try:
            for key in keys:
                self.lower[key] = 1
            if self.feasible():
                return True
            self.statistics['probe_unsat'] += 1
            core = tuple(self.solver.unsat_core())
            spec = frozenset(literal.sexpr() for literal in core)
            if spec not in self._nogoods:
                clause = z3.simplify(z3.Or([z3.Not(literal) for literal in core]))
                # Opposite bound literals have a tautological negated core.
                # An empty core instead gives False: the base is infeasible.
                if not z3.is_true(clause):
                    self.solver.add(clause)
                    self._nogoods.add(spec)
                    self.statistics['nogoods_learned'] += 1
                    self.statistics['nogood_literals'] += len(spec)
            return False
        finally:
            self.lower.update(previous)

    def extend(self):
        if self.feasible():
            model = self.solver.model()
            return [(key, int(z3.is_true(model.eval(variable, model_completion=True))))
                    for key, variable in self.variables.items()]

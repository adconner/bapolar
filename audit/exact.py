"""Exact Boolean feasibility for auditing the search's integer inequalities."""
import z3


class ExactBinaryProgram:
    checks = 0
    unsat_checks = 0

    def __init__(self, lp):
        self.lp = lp
        self.keys = list(lp.default_variable().keys())
        self.variables = {}
        by_index = {}
        self.lower = {}
        self.upper = {}
        for key in self.keys:
            entries = list(lp[key].dict().items())
            if len(entries) != 1 or entries[0][1] != 1:
                raise ValueError('expected a single binary variable')
            index = entries[0][0]
            self.variables[key] = by_index[index] = z3.Bool('x%d' % index)
            self.lower[key] = int(lp.get_min(lp[key]))
            self.upper[key] = int(lp.get_max(lp[key]))
        self.solver = z3.Solver()
        for lo, (indices, coefficients), hi in lp.constraints():
            if any(int(c) != c for c in coefficients):
                raise ValueError('nonintegral Boolean constraint')
            terms = [(by_index[i], int(c)) for i, c in zip(indices, coefficients)]
            if lo is not None:
                if int(lo) != lo:
                    raise ValueError('nonintegral lower bound')
                self.solver.add(z3.PbGe(terms, int(lo)) if terms else z3.BoolVal(0 >= lo))
            if hi is not None:
                if int(hi) != hi:
                    raise ValueError('nonintegral upper bound')
                self.solver.add(z3.PbLe(terms, int(hi)) if terms else z3.BoolVal(0 <= hi))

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

    def extend(self):
        if self.feasible():
            model = self.solver.model()
            return [(key, int(z3.is_true(model.eval(variable, model_completion=True))))
                    for key, variable in self.variables.items()]

"""Finite all-suffix certificates for arithmetic return-family reductions.

Unknown gate branches are uninterpreted exact gate expressions. Equal
expression IDs prove equality; no branch list or sampled scalar values
are substituted. A shared arbitrary boundary input at EVERY microstep
certifies the whole suffix interface, not only a finite closed vector.
"""

from prefix_return_induction import ZERO, prefix_injections, prefix_sweep


class Limit(Exception):
    pass


class IntervalEvaluator:
    def __init__(self, maximum):
        self.maximum = maximum
        self.gates = 0

    def charge(self, amount):
        if self.gates + amount > self.maximum:
            raise Limit()
        self.gates += amount

    def sweep(self, prefix):
        self.charge(len(prefix))
        return prefix_sweep(prefix)

    def step(self, prefix, d, q):
        self.charge(prefix[0][0] * len(prefix))
        state = prefix_injections((ZERO,) + prefix[1:], prefix[0])
        for _ in range(q):
            state = self.sweep(state)
        tail = state[1:]
        for _ in range(d):
            tail = self.sweep(tail)
        return (state[0],) + tail


def discover(d, q, removed, max_steps=128, max_interval_gates=5000000):
    """Search one uniform zero-prefix rule; failures do not prove nonexistence."""
    if min(d, q) < 0 or min(removed, max_steps, max_interval_gates) < 1:
        raise ValueError("invalid parameters or work budget")
    initial = ((removed + 1, None),) + (ZERO,) * removed
    current, heads = initial, []
    evaluator = IntervalEvaluator(max_interval_gates)
    status = "step_limit"
    try:
        for step in range(1, max_steps + 1):
            current = evaluator.step(current, d, q)
            if current[0][0] >= removed + 1 and all(a == ZERO for a in current[1:]):
                status = "candidate"
                break
            if current[0][1] is None or current[0][0] != current[0][1]:
                status = "variable_intermediate_head"
                break
            if current[0][0] >= removed + 1 and not any(a[0] > 0 for a in current[1:]):
                status = "ambiguous_earlier_section"
                break
            heads.append(current[0][0])
    except Limit:
        status = "interval_work_limit"
    return {"status": status, "d": d, "q": q, "removed": removed,
            "intermediate_heads": heads, "last_prefix": current,
            "interval_gate_evaluations": evaluator.gates,
            "step_budget": max_steps, "interval_gate_budget": max_interval_gates}


class SymbolicGates:
    def __init__(self, maximum=10000000):
        self.nodes = [("constant",)]
        self.lower = [0]
        self.pool = {}
        self.gates = 0
        self.maximum = maximum

    def intern(self, key, lower):
        if key not in self.pool:
            self.pool[key] = len(self.nodes)
            self.nodes.append(key)
            self.lower.append(lower)
        return self.pool[key], 0

    def variable(self, name, lower=0):
        return self.intern(("variable", name, lower), lower)

    def add(self, expression, offset):
        return expression[0], expression[1] + offset

    def minimum(self, expression):
        return self.lower[expression[0]] + expression[1]

    def gate(self, first, second):
        if self.gates >= self.maximum:
            raise Limit()
        self.gates += 1
        if first == (0, 0):
            return first, second
        if first == (0, 1):
            return self.add(second, 1), (0, 0)
        if self.minimum(first) >= 2:
            return self.add(first, -1), self.add(second, 1)
        return (self.intern(("left", first, second), int(self.minimum(first) >= 1)),
                self.intern(("right", first, second), 0))

    def sweep(self, state, skip_head=False):
        state = list(state)
        for i in range(int(skip_head), len(state) - 1):
            state[i], state[i + 1] = self.gate(state[i], state[i + 1])
        return tuple(state)


def interface_certificate(d, q, removed, heads, external=True, max_gates=10000000):
    """Certify the fixed residual program against P_(d+k) A^b on its suffix."""
    total = sum(heads) + (len(heads) + 1) * (d + q)
    exponent = total - d - removed
    if exponent < 0:
        return {"status": "negative_new_exponent"}
    calc = SymbolicGates(max_gates)
    value = calc.variable("suffix_head", 1)
    left, right = ((0, 1),) * removed + (value,), (value,)
    time = 0
    mismatches = []

    def tick(left, right, kind):
        nonlocal time
        if kind == "injection":
            left = (calc.add(left[0], 1),) + left[1:]
        if external:
            boundary = calc.variable(("shared_right_occupancy", time))
            left, right = left + (boundary,), right + (boundary,)
        first = calc.sweep(left, kind == "tail")
        second = calc.sweep(right, time >= exponent)
        if external:
            if first[-1] != second[-1]:
                mismatches.append(time)
            first, second = first[:-1], second[:-1]
        time += 1
        return first, second

    try:
        for head in [None] + list(heads):
            if head is not None:
                if left[0] != (0, head):
                    return {"status": "symbolic_head_mismatch", "time": time}
                left = ((0, 0),) + left[1:]
                for _ in range(head):
                    left, right = tick(left, right, "injection")
            for _ in range(q):
                left, right = tick(left, right, "full")
            for _ in range(d):
                left, right = tick(left, right, "tail")
    except Limit:
        return {"status": "symbolic_work_limit", "gate_evaluations": calc.gates}
    expected = (calc.add(right[0], removed),) + ((0, 0),) * removed
    return {"status": "verified" if left == expected and not mismatches else "identity_rejected",
            "external_boundary": external, "microsteps": time,
            "gate_evaluations": calc.gates, "expression_nodes": len(calc.nodes),
            "endpoint_equal": left == expected, "boundary_mismatch_times": mismatches,
            "new_d": d + 2 * removed, "new_q": exponent}


def certify(d, q, removed, heads, max_interval_gates=5000000, max_symbolic_gates=10000000):
    """Verify interval closure, first return, and both suffix boundary cases."""
    found = discover(d, q, removed, len(heads) + 1, max_interval_gates)
    if found["status"] != "candidate" or found["intermediate_heads"] != list(heads):
        raise ValueError("the supplied schedule is not a certified first return")
    open_case = interface_certificate(d, q, removed, heads, True, max_symbolic_gates)
    terminal = interface_certificate(d, q, removed, heads, False, max_symbolic_gates)
    if open_case["status"] != "verified" or terminal["status"] != "verified":
        raise ValueError("the arithmetic family does not close under this certificate")
    return {"status": "certified", "d": d, "q": q, "removed": removed,
            "returns": len(heads) + 1, "intermediate_heads": list(heads),
            "new_d": open_case["new_d"], "new_q": open_case["new_q"],
            "new_weight_constant": removed + sum(heads) + (len(heads) + 1) * (d + q),
            "interval_gate_evaluations": found["interval_gate_evaluations"],
            "open_suffix": open_case, "terminal_suffix": terminal}

"""Small, explicitly enumerative experiments; not an accelerated counter."""

from collections import Counter
from itertools import permutations
from random import Random

from arithmetic_return_family import exchange, inverse_sweep, work_ledger
from snaperz import catalan_number, states, sweep
from whirling_recognition import local_gate, ordinary_gate


def inverse_gate(state, position):
    a, b = state[position:position + 2]
    pair = (a, b) if a == 0 else (1, a - 1) if b == 0 else (a + 1, b - 1)
    return state[:position] + pair + state[position + 2:]


def mixed_sweep(state, guards=None, inverses=(), order=None):
    """A deliberately modified map; its period is not a physical pulse count."""
    state = tuple(state)
    order = range(len(state) - 1) if order is None else order
    guards = set(range(len(state) - 1)) if guards is None else set(guards)
    inverses = set(inverses)
    if not inverses <= guards:
        raise ValueError("this experiment only reverses guarded gates")
    for position in order:
        action = inverse_gate if position in inverses else (
            local_gate if position in guards else ordinary_gate)
        state = action(state, position)
    return state


def order_conjugator(order):
    """Return a gate word C with A=C T_order C^-1 and C(root)=root.

    Move the next smallest gate to the sorted prefix. The intervening
    gates commute with that prefix and can be cyclically moved to the
    end. Each such rotation conjugates by gates with indices >=1.
    """
    current = list(order)
    if sorted(current) != list(range(len(current))):
        raise ValueError("each gate must occur exactly once")
    word = []
    for position in range(len(current)):
        location = current.index(position)
        block = current[position:location]
        assert all(i > position for i in block)
        word.extend(block)
        current = current[:position] + current[location:] + block
    assert current == list(range(len(current)))
    return tuple(word)


def apply_word(state, word):
    for position in word:
        state = local_gate(state, position)
    return state


def signed_family_step(state, d, q, work=None):
    """Explore negative exponents without assigning a physical return weight."""
    state = exchange(state, work)

    def power(vector, exponent, kind):
        if len(vector) < 2:
            return vector
        if work is not None:
            work[kind] += abs(exponent)
            work["gate_evaluations"] += abs(exponent) * (len(vector) - 1)
        action = sweep if exponent >= 0 else inverse_sweep
        for _ in range(abs(exponent)):
            vector = action(vector)
        return vector

    state = power(state, q, "full_sweeps")
    return (state[0],) + power(state[1:], d, "tail_sweeps")


def end_zero_lift(state, amount):
    if amount < 0:
        raise ValueError("nonnegative lift required")
    return (state[0] + amount,) + tuple(state[1:]) + (0,) * amount


def reduced_negative_family_count(width, d, amount, max_states=100000):
    """Count a modified weighted map using the proved variable-width lift.

    F_(d,-r) on the lifted root cycle is conjugate to F_(d,0) in
    width-r coordinates, with the same formal weights. No physical pulse
    interpretation for the original Snaperz map is asserted.
    """
    if not 1 <= amount < width or d < 0:
        raise ValueError("require 1<=amount<width and a nonnegative d")
    from return_family_table import table_count
    result = table_count(width - amount, d, 0, max_states)
    result.update({"kind": "negative_family_reduced_count", "original_width": width,
                   "original_mass": width, "original_d": d, "original_q": -amount,
                   "removed": amount,
                   "scope": "exact modified weighted-family cycle; not original physical pulses"})
    return result


def explicit_cycle(action, root, max_steps=100000):
    state = root
    for step in range(1, max_steps + 1):
        state = action(state)
        if state == root:
            return {"status": "complete", "period": step}
    return {"status": "step_limit", "executed_steps": max_steps}


class GateTables:
    """Pay once for all Catalan states; use only for small diagnostic atlases."""

    def __init__(self, width, max_states=20000):
        if width < 2 or catalan_number(width) > max_states:
            raise ValueError("width or explicit Catalan-state budget rejected")
        self.width = width
        self.states = tuple(states(width))
        index = {state: i for i, state in enumerate(self.states)}
        self.root = index[(width,) + (0,) * (width - 1)]
        self.guarded, self.ordinary, self.inverse = [], [], []
        for position in range(width - 1):
            forward = [index[local_gate(x, position)] for x in self.states]
            inverse = [-1] * len(forward)
            for source, target in enumerate(forward):
                assert inverse[target] == -1
                inverse[target] = source
            self.guarded.append(forward)
            self.inverse.append(inverse)
            self.ordinary.append([index[ordinary_gate(x, position)] for x in self.states])
        self.statistics = {
            "explicit_states": len(self.states),
            "construction_gate_evaluations": 2 * (width - 1) * len(self.states),
            "inverse_table_entries": (width - 1) * len(self.states),
            "orbit_table_lookups": 0,
        }

    def root_period(self, guards=None, inverses=(), order=None):
        guards = set(range(self.width - 1)) if guards is None else set(guards)
        inverses = set(inverses)
        if not inverses <= guards:
            raise ValueError("inverse gates must be guarded")
        order = tuple(range(self.width - 1)) if order is None else tuple(order)
        if sorted(order) != list(range(self.width - 1)):
            raise ValueError("each gate must occur exactly once")
        tables = [(self.inverse if i in inverses else self.guarded if i in guards
                   else self.ordinary)[i] for i in order]
        current = self.root
        for period in range(1, len(self.states) + 1):
            for table in tables:
                current = table[current]
            if current == self.root:
                self.statistics["orbit_table_lookups"] += period * len(tables)
                return period
        raise AssertionError("a permutation failed to return within its domain")


def subset_atlas(tables, kind):
    width = tables.width
    # Guarding gate zero changes nothing on Catalan states.
    positions = tuple(range(1, width - 1)) if kind == "guards" else tuple(range(width - 1))
    if kind not in ("guards", "directions"):
        raise ValueError("unknown atlas")
    before = tables.statistics["orbit_table_lookups"]
    rows = []
    for mask in range(1 << len(positions)):
        selected = [position for bit, position in enumerate(positions) if mask >> bit & 1]
        period = (tables.root_period(guards=selected) if kind == "guards"
                  else tables.root_period(inverses=selected))
        rows.append({"mask": mask, "selected_positions": selected, "period": period})
    canonical = tables.root_period()
    values = [row["period"] for row in rows]
    return {
        "kind": kind + "_atlas", "width": width, "rows": rows,
        "canonical_period": canonical, "minimum": min(values), "maximum": max(values),
        "strictly_shorter_than_canonical": sum(value < canonical for value in values),
        "equal_to_canonical": values.count(canonical), "cases": len(rows),
        "period_histogram": sorted(Counter(values).items()),
        "orbit_table_lookups": tables.statistics["orbit_table_lookups"] - before,
        "scope": "complete finite atlas of modified maps; no asymptotic inference",
    }


def order_audit(tables, random_cases=100):
    width = tables.width
    rng = Random(width)
    if width <= 7:
        orders = list(permutations(range(width - 1)))
    else:
        orders = {tuple(range(width - 1)), tuple(reversed(range(width - 1)))}
        while len(orders) < random_cases:
            orders.add(tuple(rng.sample(range(width - 1), width - 1)))
        orders = sorted(orders)
    baseline = tables.root_period()
    counts = Counter(tables.root_period(order=order) for order in orders)
    return {"kind": "gate_order_audit", "width": width, "cases": len(orders),
            "exhaustive": width <= 7, "period_histogram": sorted(counts.items()),
            "canonical_period": baseline, "all_equal": set(counts) == {baseline}}


def family_cycle(width, d, q, max_steps=50000, max_gates=2000000):
    root = (width,) + (0,) * (width - 1)
    state, work = root, work_ledger()
    for step in range(1, max_steps + 1):
        next_cost = ((width - 1) * (abs(q) + min(state[0], width - 1))
                     + max(0, width - 2) * abs(d))
        if work["gate_evaluations"] + next_cost > max_gates:
            return {"status": "gate_limit", "width": width, "d": d, "q": q,
                    "statistics": work}
        work["family_steps"] += 1
        state = signed_family_step(state, d, q, work)
        if state == root:
            return {"status": "complete", "width": width, "d": d, "q": q,
                    "family_period": step, "statistics": work,
                    "scope": "unweighted family period, not physical pulses"}
    return {"status": "step_limit", "width": width, "d": d, "q": q,
            "statistics": work}


def driven_inverse_front(steps):
    """Infinite zero suffix, represented by its exact finite active prefix.

    Inject one at the head, apply inverse G_0, then forward G_i for i>=1.
    Padding by one zero suffices: any newly exported terminal 1 cannot
    change on meeting the next zero. No finite right wall is substituted.
    """
    state = [0]
    pile_times, snapshots, maximum, gates = [], [], 0, 0
    for time in range(1, steps + 1):
        if len(state) == 1:
            state.append(0)
        a, b = state[0] + 1, state[1]
        state[0], state[1] = (1, a - 1) if b == 0 else (a + 1, b - 1)
        gates += 1
        state.append(0)
        for i in range(1, len(state) - 1):
            a, b = state[i:i + 2]
            if a == 1:
                state[i], state[i + 1] = b + 1, 0
            elif a >= 2:
                state[i], state[i + 1] = a - 1, b + 1
            gates += 1
        while len(state) > 1 and state[-1] == 0:
            state.pop()
        maximum = max(maximum, len(state))
        if state[0] == time:
            pile_times.append(time)
        if time < 32 or time & (time + 1) == 0 or time == steps:
            snapshots.append({"time": time, "head": state[0], "support_length": len(state)})
    return {"kind": "driven_inverse_front", "steps": steps, "pile_times": pile_times,
            "maximum_support_length": maximum, "snapshots": snapshots,
            "gate_evaluations": gates,
            "scope": "modified driven process, not the original zero-input dynamics"}

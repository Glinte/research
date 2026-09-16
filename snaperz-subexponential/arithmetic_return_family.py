"""A two-parameter family of weighted, branch-changing return maps.

E(a,z)=J^a(0,z), P_d(a,z)=(a,A^d z), F_(d,q)=P_d A^q E.
The canonical instances below are supported by explicit induction
certificates. Ordinary sweep powers remain explicitly charged operations.
"""

from dataclasses import dataclass

from snaperz import sweep


def inverse_sweep(state):
    state = list(state)
    for i in range(len(state) - 2, -1, -1):
        a, b = state[i:i + 2]
        if a == 0:
            continue
        if b == 0:
            state[i], state[i + 1] = 1, a - 1
        else:
            state[i], state[i + 1] = a + 1, b - 1
    return tuple(state)


def work_ledger():
    return {"family_steps": 0, "full_sweeps": 0, "tail_sweeps": 0,
            "injection_sweeps": 0, "gate_evaluations": 0,
            "midpoint_physical_sweeps": 0, "decoding_inverse_sweeps": 0}


def sweep_power(state, count, work=None, kind="full_sweeps"):
    state = tuple(state)
    if count < 0:
        raise ValueError("nonnegative sweep exponent required")
    if len(state) <= 1:
        return state
    if work is not None:
        work[kind] += count
        work["gate_evaluations"] += count * (len(state) - 1)
    for _ in range(count):
        state = sweep(state)
    return state


def tail_power(state, count, work=None):
    return (state[0],) + sweep_power(state[1:], count, work, "tail_sweeps")


def exchange(state, work=None):
    """Compute E(a,z)=J^a(0,z), retaining the proved injection shortcut."""
    if not state or state[0] < 1 or any(a < 0 for a in state):
        raise ValueError("a nonnegative state with positive head is required")
    count = state[0]
    state = (0,) + tuple(state[1:])
    explicit = min(count, len(state) - 1)
    if work is not None:
        work["injection_sweeps"] += explicit
        work["gate_evaluations"] += explicit * (len(state) - 1)
    for _ in range(explicit):
        state = sweep((state[0] + 1,) + state[1:])
    return state[:-1] + (state[-1] + count - explicit,)


@dataclass(frozen=True)
class Family:
    d: int
    q: int

    def __post_init__(self):
        if any(type(a) is not int or a < 0 for a in (self.d, self.q)):
            raise ValueError("nonnegative integer family parameters required")

    @property
    def constant(self):
        return self.d + self.q

    def step(self, state, work=None):
        if work is not None:
            work["family_steps"] += 1
        duration = state[0] + self.constant
        intermediate = sweep_power(exchange(state, work), self.q, work)
        return tail_power(intermediate, self.d, work), duration


CANONICAL_FAMILIES = {
    2: Family(3, 1),
    3: Family(5, 0),
    4: Family(7, 5),
    8: Family(15, 15),
    16: Family(31, 435),
}


def decode_canonical(state, removed, work=None):
    """Undo the tail conjugacy at a certified canonical return section."""
    if removed not in CANONICAL_FAMILIES:
        raise ValueError("no canonical reduction certificate for this prefix")
    tail = tuple(state[1:])
    if len(tail) >= 2:
        if work is not None:
            work["decoding_inverse_sweeps"] += removed - 1
            work["gate_evaluations"] += (removed - 1) * (len(tail) - 1)
        for _ in range(removed - 1):
            tail = inverse_sweep(tail)
    return (state[0] + removed,) + (0,) * removed + tail


def canonical_count(width, removed=16, max_steps=150000):
    if removed not in CANONICAL_FAMILIES or width <= removed or max_steps < 1:
        raise ValueError("a certified prefix, larger width, and positive budget are required")
    family = CANONICAL_FAMILIES[removed]
    dimension = width - removed
    root = (dimension,) + (0,) * (dimension - 1)
    state, elapsed, work = root, 0, work_ledger()
    for steps in range(1, max_steps + 1):
        state, duration = family.step(state, work)
        elapsed += duration
        if state == root:
            break
    else:
        return {"status": "step_limit", "width": width, "removed": removed,
                "family": [family.d, family.q], "elapsed_sweeps": elapsed,
                "statistics": work}
    period_work = dict(work)
    midpoint = None
    if elapsed % 2 == 0:
        state, remaining = root, elapsed // 2
        while True:
            duration = state[0] + family.constant
            if remaining < duration:
                midpoint = decode_canonical(state, removed, work)
                work["midpoint_physical_sweeps"] += remaining
                work["gate_evaluations"] += remaining * (width - 1)
                for _ in range(remaining):
                    midpoint = sweep(midpoint)
                break
            state, _ = family.step(state, work)
            remaining -= duration
    epsilon = int(midpoint is not None and midpoint[-1] > 0)
    return {"status": "complete", "width": width, "removed": removed,
            "dimension": dimension, "family": [family.d, family.q],
            "period": elapsed, "midpoint": midpoint, "epsilon": epsilon,
            "pulses": (1 + epsilon) * elapsed - width + 1,
            "period_statistics": period_work, "total_statistics": work}


def section_return(family, reduced, removed, max_steps=100000):
    """Literal induced F return, used only to audit proposed further rules."""
    root = (reduced[0] + removed,) + (0,) * removed + tuple(reduced[1:])
    state, elapsed = root, 0
    heads = []
    for step in range(1, max_steps + 1):
        heads.append(state[0])
        state, duration = family.step(state)
        elapsed += duration
        if state[0] >= removed + 1 and not any(state[1:removed + 1]):
            normalized_input = tail_power(tuple(reduced), removed)
            normalized_output = tail_power((state[0] - removed,) + state[removed + 1:], removed)
            candidate_q = elapsed - reduced[0] - (family.d + 2 * removed)
            candidate = (None if candidate_q < 0 else
                         Family(family.d + 2 * removed, candidate_q).step(normalized_input)[0])
            return {"input": list(reduced), "removed": removed, "steps": step,
                    "heads": heads, "duration": elapsed,
                    "duration_minus_head": elapsed - reduced[0],
                    "normalized_input": normalized_input,
                    "normalized_output": normalized_output,
                    "candidate_q": candidate_q, "candidate_output": candidate,
                    "dynamic_exponent_identity": candidate == normalized_output}
    raise TimeoutError("no induced return within the explicit step budget")

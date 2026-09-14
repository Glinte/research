"""Weighted return to x_1=0, x_0>=2, with variable total mass.

The injection power is accelerated exactly. No small bound on the number
of induced return steps is assumed or proved.
"""

from dataclasses import dataclass

from snaperz import sweep


def injection_power(x, steps):
    """Compute (A o increment_first)^steps in O(len(x)^2) gate work."""
    x = tuple(x)
    if not x or steps < 0 or any(a < 0 for a in x):
        raise ValueError("nonempty nonnegative state and nonnegative time required")
    explicit = min(steps, len(x) - 1)
    for _ in range(explicit):
        x = sweep((x[0] + 1,) + x[1:])
    return x[:-1] + (x[-1] + steps - explicit,)


def decode(y):
    if len(y) < 2 or any(a < 0 for a in y):
        raise ValueError("at least two nonnegative section coordinates required")
    return (y[0] + 2, 0) + tuple(y[1:])


def return_step(y):
    """Return (next section coordinates, first-return duration)."""
    y = tuple(y)
    decode(y)  # validate
    u, c, *z = y
    tail = (0,) + sweep(z)
    return (c,) + sweep(injection_power(tail, u)), u + 2


def within_return(y, t):
    """Random access to a weighted section excursion, including its endpoint."""
    x = decode(y)
    if not 0 <= t <= x[0]:
        raise ValueError("time outside the first-return block")
    if t == 0:
        return x
    u, c, *z = y
    tail = (0,) + sweep(z)
    if t == u + 2:
        return (c + 2, 0) + sweep(injection_power(tail, u))
    return (u + 2 - t, c + 1) + injection_power(tail, t - 1)


@dataclass(frozen=True, slots=True)
class Affine:
    slope: int = 0
    offset: int = 0

    def __add__(self, other):
        if isinstance(other, int):
            return Affine(self.slope, self.offset + other)
        return Affine(self.slope + other.slope, self.offset + other.offset)

    def __sub__(self, other):
        if isinstance(other, int):
            return Affine(self.slope, self.offset - other)
        return Affine(self.slope - other.slope, self.offset - other.offset)

    def at(self, mass):
        return self.slope * mass + self.offset

    def json(self):
        return [self.slope, self.offset]


ZERO = Affine()


class LargeMass:
    """Accumulate inequalities proving every chosen branch on M>=lower."""

    def __init__(self, lower):
        self.lower = lower
        self.gates = 0

    def at_least(self, a, value):
        if a.slope == 0:
            if a.offset < value:
                raise ValueError("the constant cannot satisfy the inequality")
        elif a.slope == 1:
            self.lower = max(self.lower, value - a.offset)
        else:
            raise ValueError("this construction expects a single mass payload")

    def sweep(self, x):
        x = list(x)
        for i in range(len(x) - 1):
            self.gates += 1
            a = x[i]
            if a == ZERO:
                continue
            if a == Affine(0, 1):
                x[i], x[i + 1] = x[i + 1] + 1, ZERO
            else:
                self.at_least(a, 2)
                x[i], x[i + 1] = a - 1, x[i + 1] + 1
        return tuple(x)

    def injection_power(self, x, steps):
        if steps.slope:
            explicit = len(x) - 1
            self.at_least(steps, explicit)
        else:
            if steps.offset < 0:
                raise ValueError("negative injection count")
            explicit = min(steps.offset, len(x) - 1)
        for _ in range(explicit):
            x = self.sweep((x[0] + 1,) + x[1:])
        return x[:-1] + (x[-1] + steps - explicit,)

    def step(self, y):
        u, c, *z = y
        tail = (ZERO,) + self.sweep(z)
        return (c,) + self.sweep(self.injection_power(tail, u)), u + 2


def asymptotic_trace(width, max_returns=10000):
    """Try a symbolic root lap valid for every M above a proved threshold.

    Raising the threshold narrows the formula's domain. In particular it
    must never be silently applied at the canonical M=width below that
    threshold. Exhausting the return budget is inconclusive.
    """
    if width < 3 or max_returns < 1:
        raise ValueError("width>=3 and a positive return budget required")
    domain = LargeMass(width)
    root = (Affine(1, -2),) + (ZERO,) * (width - 2)
    y, elapsed = root, ZERO
    states, seen = [], set()
    for _ in range(max_returns):
        if y in seen:
            raise AssertionError("a first-return permutation entered a non-root cycle")
        seen.add(y)
        states.append(y)
        y, weight = domain.step(y)
        elapsed += weight
        if y == root:
            # A different affine section state can coincide with the root
            # at an isolated mass. Exclude every such specialization so
            # this is a primitive period throughout the reported domain.
            exceptional = []
            for previous in states[1:]:
                candidate = None
                possible = True
                for a, b in zip(previous, root):
                    d = a - b
                    if d.slope == 0:
                        possible &= d.offset == 0
                    elif (-d.offset) % d.slope:
                        possible = False
                    else:
                        value = (-d.offset) // d.slope
                        if candidate is not None and candidate != value:
                            possible = False
                        candidate = value
                if possible and candidate is not None and candidate >= width:
                    exceptional.append(candidate)
                    domain.lower = max(domain.lower, candidate + 1)
            return {"status": "formula", "width": width, "min_mass": domain.lower,
                    "returns": len(states), "period": elapsed,
                    "states": states, "gates": domain.gates,
                    "excluded_root_specializations": sorted(set(exceptional))}
    return {"status": "return_limit", "width": width, "min_mass": domain.lower,
            "returns": len(states), "gates": domain.gates}


def specialize(trace, mass):
    """Evaluate a proved trace, including its midpoint state, without a lap scan."""
    if trace["status"] != "formula" or mass < trace["min_mass"]:
        raise ValueError("no proved formula for this mass")
    period = trace["period"].at(mass)
    midpoint = None
    if period % 2 == 0:
        remaining = period // 2
        for symbolic in trace["states"]:
            y = tuple(a.at(mass) for a in symbolic)
            duration = y[0] + 2
            if remaining < duration:
                midpoint = within_return(y, remaining)
                break
            remaining -= duration
        assert midpoint is not None
    return {"period": period, "midpoint": midpoint}

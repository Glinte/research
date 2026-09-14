"""Exact, guarded affine-loop acceleration of weighted section returns.

Candidate loops are discovered from coarse states, then proved on an
integer ray before any iterations are skipped. This is a flat-loop
prototype: discovery history restarts after a jump. It does not claim a
subexponential bound in the canonical width.
"""

from dataclasses import dataclass

from weighted_return import return_step, within_return


@dataclass(frozen=True, slots=True)
class Line:
    base: int
    delta: int = 0

    def __add__(self, other):
        if isinstance(other, int):
            return Line(self.base + other, self.delta)
        return Line(self.base + other.base, self.delta + other.delta)

    def __sub__(self, other):
        if isinstance(other, int):
            return Line(self.base - other, self.delta)
        return Line(self.base - other.base, self.delta - other.delta)

    def at(self, j):
        return self.base + j * self.delta


class Rejected(Exception):
    pass


class Ray:
    def __init__(self):
        self.limit = None
        self.gates = 0
        self.returns = 0

    def equal(self, value, constant):
        assert value.base == constant
        if value.delta:
            raise Rejected("an equality guard changes on the next iteration")

    def lower(self, value, constant):
        assert value.base >= constant
        if value.delta < 0:
            limit = (value.base - constant) // (-value.delta)
            self.limit = limit if self.limit is None else min(self.limit, limit)
            if self.limit == 0:
                raise Rejected("an inequality guard fails on the next iteration")

    def sweep(self, x):
        x = list(x)
        for i in range(len(x) - 1):
            self.gates += 1
            a = x[i]
            if a.base == 0:
                self.equal(a, 0)
            elif a.base == 1:
                self.equal(a, 1)
                x[i], x[i + 1] = x[i + 1] + 1, Line(0)
            else:
                self.lower(a, 2)
                x[i], x[i + 1] = a - 1, x[i + 1] + 1
        return tuple(x)

    def inject(self, x, steps):
        cutoff = len(x) - 1
        if steps.base >= cutoff:
            self.lower(steps, cutoff)
            explicit = cutoff
        else:
            self.equal(steps, steps.base)
            explicit = steps.base
        for _ in range(explicit):
            x = self.sweep((x[0] + 1,) + x[1:])
        return x[:-1] + (x[-1] + steps - explicit,)

    def step(self, y):
        self.returns += 1
        u, c, *z = y
        return (c,) + self.sweep(self.inject((Line(0),) + self.sweep(z), u)), u + 2


@dataclass(frozen=True, slots=True)
class Single:
    state: tuple
    duration: int

    def at(self, time):
        return within_return(self.state, time)


@dataclass(frozen=True, slots=True)
class Repeat:
    """Iterations j=1,...,repetitions; iteration zero was already executed."""

    prefixes: tuple
    weight: Line
    repetitions: int

    def time_before(self, count):
        return (count * self.weight.base
                + self.weight.delta * count * (count + 1) // 2)

    @property
    def duration(self):
        return self.time_before(self.repetitions)

    def at(self, time):
        if not 0 <= time < self.duration:
            raise ValueError("time outside the repeated block")
        low, high = 0, self.repetitions
        while low + 1 < high:
            middle = (low + high) // 2
            if self.time_before(middle) <= time:
                low = middle
            else:
                high = middle
        j = low + 1
        remaining = time - self.time_before(low)
        for prefix in self.prefixes:
            state = tuple(a.at(j) for a in prefix)
            weight = state[0] + 2
            if remaining < weight:
                return within_return(state, remaining)
            remaining -= weight
        raise AssertionError("invalid repeated-block time sum")


def root_index(prefix, root):
    """Solve prefix(j)=root exactly; None means there is no integer solution."""
    answer = None
    for a, target in zip(prefix, root):
        if a.delta == 0:
            if a.base != target:
                return None
        else:
            quotient, remainder = divmod(target - a.base, a.delta)
            if remainder or (answer is not None and answer != quotient):
                return None
            answer = quotient
    # A constant root prefix would mean the already-observed cycle hit the
    # root. It cannot occur inside a candidate before the first return.
    if answer is None:
        raise AssertionError("the candidate already contains a constant root")
    return answer


def certify_loop(base, current, steps, root, stats):
    delta = tuple(b - a for a, b in zip(base, current))
    if not any(delta):
        return None
    ray = Ray()
    start = tuple(Line(a, d) for a, d in zip(base, delta))
    y, weight, prefixes = start, Line(0), []
    try:
        for a in start:
            ray.lower(a, 0)
        for _ in range(steps):
            prefixes.append(y)
            y, w = ray.step(y)
            weight += w
        if y != tuple(Line(a.base + a.delta, a.delta) for a in start):
            raise Rejected("the cycle does not preserve its displacement")
        assert ray.limit is not None  # Nonzero mass-preserving delta has a negative entry.
        repetitions = ray.limit
        for phase, prefix in enumerate(prefixes):
            j = root_index(prefix, root)
            last = ray.limit + (phase == 0)
            if j is not None and 1 <= j <= last:
                repetitions = min(repetitions, j - 1)
        if repetitions < 1:
            raise Rejected("a root encounter prevents a complete extra iteration")
        block = Repeat(tuple(prefixes), weight, repetitions)
        endpoint = tuple(a.at(repetitions + 1) for a in start)
        assert block.duration > 0 and sum(endpoint) == sum(base) and min(endpoint) >= 0
        return block, endpoint
    except Rejected as error:
        name = str(error)
        stats["rejections"][name] = stats["rejections"].get(name, 0) + 1
        return None
    finally:
        stats["proof_gate_evaluations"] += ray.gates
        stats["proof_return_evaluations"] += ray.returns


def accelerated_count(width, mass=None, max_explicit=100000, max_cycle=128,
                      with_blocks=False):
    """Count exactly or return an explicit work-limit status.

    Physical pulses are returned only when mass=width, the original problem.
    Every skipped return has a guarded certificate, and first-root checking
    and midpoint evaluation include the skipped portion.
    """
    mass = width if mass is None else mass
    if width < 3 or mass < 2 or max_explicit < 1 or max_cycle < 1:
        raise ValueError("width>=3, mass>=2 and positive budgets required")
    root = (mass - 2,) + (0,) * (width - 2)
    y, elapsed = root, 0
    blocks, history, recent = [], [], {}
    stats = {"explicit_returns": 0, "skipped_returns": 0, "jumps": 0,
             "proof_gate_evaluations": 0, "proof_return_evaluations": 0,
             "candidates": 0, "rejections": {}}
    while stats["explicit_returns"] < max_explicit:
        key = (min(y[0], width - 3),) + tuple(min(a, 2) for a in y[1:])
        previous = recent.get(key)
        if previous is not None and 1 <= len(history) - previous <= max_cycle:
            steps = len(history) - previous
            stats["candidates"] += 1
            jump = certify_loop(history[previous], y, steps, root, stats)
            if jump is not None:
                block, y = jump
                blocks.append(block)
                elapsed += block.duration
                stats["skipped_returns"] += steps * block.repetitions
                stats["jumps"] += 1
                history, recent = [], {}
                if y == root:
                    break
                continue
        recent[key] = len(history)
        history.append(y)
        next_y, weight = return_step(y)
        blocks.append(Single(y, weight))
        elapsed += weight
        stats["explicit_returns"] += 1
        y = next_y
        if y == root:
            break
    if y != root:
        return {"status": "return_limit", "width": width, "mass": mass,
                "elapsed_sweeps": elapsed, "statistics": stats}
    midpoint = None
    if elapsed % 2 == 0:
        remaining = elapsed // 2
        for block in blocks:
            if remaining < block.duration:
                midpoint = block.at(remaining)
                break
            remaining -= block.duration
        assert midpoint is not None
    result = {"status": "exact", "width": width, "mass": mass,
              "period": elapsed, "midpoint": midpoint, "statistics": stats}
    if mass == width:
        epsilon = int(midpoint is not None and midpoint[-1] > 0)
        result.update({"epsilon": epsilon, "pulses": (1 + epsilon) * elapsed - width + 1})
    if with_blocks:
        result["blocks"] = blocks
    return result

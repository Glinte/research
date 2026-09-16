"""Certify a numeric accelerated trace on an arithmetic progression of masses.

Every branch and selected floor bound is checked as an integer inequality.
Refining a residue class makes the floor expressions affine in its quotient.
The resulting period is an integer-valued quadratic polynomial. The method
may return only a bounded chamber or reject a trace; uniform coverage is
not assumed.
"""

from dataclasses import dataclass
from math import gcd

from weighted_return import Affine
from affine_return_acceleration import Line, Repeat, Single, accelerated_count


def scale(a, factor):
    return Affine(a.slope * factor, a.offset * factor)


def ceil_div(a, b):
    return -((-a) // b)


class Refine(Exception):
    def __init__(self, factor):
        self.factor = factor


class Unsupported(Exception):
    pass


class Domain:
    def __init__(self, width, sample_mass, modulus):
        self.modulus = modulus
        self.residue = sample_mass % modulus
        self.sample = (sample_mass - self.residue) // modulus
        self.low = max(0, ceil_div(width - self.residue, modulus))
        self.high = None
        self.guards = 0

    def check(self):
        assert self.low <= self.sample
        assert self.high is None or self.sample <= self.high

    def lower(self, a, value=0):
        self.guards += 1
        assert a.at(self.sample) >= value
        if a.slope > 0:
            self.low = max(self.low, ceil_div(value - a.offset, a.slope))
        elif a.slope < 0:
            upper = (a.offset - value) // (-a.slope)
            self.high = upper if self.high is None else min(self.high, upper)
        else:
            assert a.offset >= value
        self.check()

    def equal(self, a, value=0):
        self.guards += 1
        assert a.at(self.sample) == value
        if a.slope:
            q, r = divmod(value - a.offset, a.slope)
            assert r == 0
            self.low = max(self.low, q)
            self.high = q if self.high is None else min(self.high, q)
        else:
            assert a.offset == value
        self.check()

    def exclude_zero(self, a):
        assert a.at(self.sample) != 0
        if not a.slope:
            return
        q, r = divmod(-a.offset, a.slope)
        if r:
            return
        if q < self.sample:
            self.low = max(self.low, q + 1)
        else:
            self.high = q - 1 if self.high is None else min(self.high, q - 1)
        self.check()

    def floor(self, a, divisor):
        assert divisor > 0
        if a.slope % divisor:
            raise Refine(divisor // gcd(abs(a.slope), divisor))
        return Affine(a.slope // divisor, a.offset // divisor)

    def minimum(self, values):
        chosen = min(values, key=lambda a: a.at(self.sample))
        for a in values:
            self.lower(a - chosen)
        return chosen


@dataclass(frozen=True, slots=True)
class ParamLine:
    base: Affine
    delta: int = 0

    def __add__(self, other):
        if isinstance(other, int):
            return ParamLine(self.base + other, self.delta)
        return ParamLine(self.base + other.base, self.delta + other.delta)

    def __sub__(self, other):
        if isinstance(other, int):
            return ParamLine(self.base - other, self.delta)
        return ParamLine(self.base - other.base, self.delta - other.delta)


class ParamRay:
    def __init__(self, domain):
        self.domain = domain
        self.bounds = []

    def equal(self, a, value):
        if a.delta:
            raise Unsupported("a repeated equality changes with the loop index")
        self.domain.equal(a.base, value)

    def lower(self, a, value):
        self.domain.lower(a.base, value)
        if a.delta < 0:
            self.bounds.append(self.domain.floor(a.base - value, -a.delta))

    def sweep(self, x):
        x = list(x)
        for i in range(len(x) - 1):
            a = x[i]
            sample = a.base.at(self.domain.sample)
            if sample == 0:
                self.equal(a, 0)
            elif sample == 1:
                self.equal(a, 1)
                x[i], x[i + 1] = x[i + 1] + 1, ParamLine(Affine())
            else:
                self.lower(a, 2)
                x[i], x[i + 1] = a - 1, x[i + 1] + 1
        return tuple(x)

    def inject(self, x, steps):
        cutoff = len(x) - 1
        sample = steps.base.at(self.domain.sample)
        if sample >= cutoff:
            self.lower(steps, cutoff)
            explicit = cutoff
        else:
            self.equal(steps, sample)
            explicit = sample
        for _ in range(explicit):
            x = self.sweep((x[0] + 1,) + x[1:])
        return x[:-1] + (x[-1] + steps - explicit,)

    def step(self, y):
        u, c, *z = y
        tail = (ParamLine(Affine()),) + self.sweep(z)
        return (c,) + self.sweep(self.inject(tail, u)), u + 2


def forbid_root(state, root, domain):
    differences = [a - b for a, b in zip(state, root)]
    for d in differences:
        if d.at(domain.sample) != 0:
            # Keeping even one differing coordinate suffices.
            domain.exclude_zero(d)
            return
    raise AssertionError("an intermediate state is already the root")


def root_line(prefix, root, domain):
    """A root encounter index affine in the mass quotient, or no encounter."""
    differences = [b - a.base for a, b in zip(prefix, root)]
    for a, difference in zip(prefix, differences):
        if a.delta == 0:
            if difference.at(domain.sample) != 0:
                domain.exclude_zero(difference)
                return None
            domain.equal(difference)
    nonzero = [(a.delta, d) for a, d in zip(prefix, differences) if a.delta]
    if not nonzero:
        raise Unsupported("a repeated prefix is identically the root")
    delta, numerator = nonzero[0]
    divisor = abs(delta)
    if numerator.slope % divisor:
        raise Refine(divisor // gcd(abs(numerator.slope), divisor))
    if numerator.offset % divisor:
        return None
    index = Affine(numerator.slope // delta, numerator.offset // delta)
    for delta, difference in nonzero[1:]:
        error = difference - scale(index, delta)
        if error.at(domain.sample) != 0:
            domain.exclude_zero(error)
            return None
        domain.equal(error)
    return index


def product(a, b):
    """Coefficients in 1,q,binom(q,2), all integers."""
    square = a.slope * b.slope
    return (a.offset * b.offset,
            square + a.slope * b.offset + a.offset * b.slope,
            2 * square)


def triangular(a):
    return (a.offset * (a.offset + 1) // 2,
            a.slope * (a.slope + 2 * a.offset + 1) // 2,
            a.slope * a.slope)


@dataclass(frozen=True, slots=True)
class ParamSingle:
    state: tuple
    weight: Affine

    def at(self, q):
        return Single(tuple(a.at(q) for a in self.state), self.weight.at(q))


@dataclass(frozen=True, slots=True)
class ParamRepeat:
    prefixes: tuple
    weight: ParamLine
    repetitions: Affine

    def at(self, q):
        prefixes = tuple(tuple(Line(a.base.at(q), a.delta) for a in p)
                         for p in self.prefixes)
        return Repeat(prefixes, Line(self.weight.base.at(q), self.weight.delta),
                      self.repetitions.at(q))


def replay(discovery, modulus):
    width, mass = discovery["width"], discovery["mass"]
    domain = Domain(width, mass, modulus)
    root = (Affine(modulus, domain.residue - 2),) + (Affine(),) * (width - 2)
    current, history, blocks = root, [], []
    period = [0, 0, 0]
    for position, original in enumerate(discovery["blocks"]):
        if isinstance(original, Single):
            assert tuple(a.at(domain.sample) for a in current) == original.state
            history.append(current)
            ray = ParamRay(domain)
            after, weight = ray.step(tuple(ParamLine(a) for a in current))
            assert all(a.delta == 0 for a in after) and weight.delta == 0
            blocks.append(ParamSingle(current, weight.base))
            current = tuple(a.base for a in after)
            period[0] += weight.base.offset
            period[1] += weight.base.slope
        else:
            steps = len(original.prefixes)
            base = history[-steps]
            difference = tuple(a - b for a, b in zip(current, base))
            if any(a.slope for a in difference):
                raise Unsupported("loop displacement depends on the mass quotient")
            delta = tuple(a.offset for a in difference)
            start = tuple(ParamLine(a, d) for a, d in zip(base, delta))
            ray = ParamRay(domain)
            for a in start:
                ray.lower(a, 0)
            state, weight, prefixes = start, ParamLine(Affine()), []
            for _ in range(steps):
                prefixes.append(state)
                state, w = ray.step(state)
                weight += w
            for before, after in zip(start, state):
                if before.delta != after.delta:
                    raise Unsupported("displacement changes under one loop")
                domain.equal(after.base - before.base - before.delta)
            if not ray.bounds:
                raise Unsupported("no finite guard bound")
            limit = domain.minimum(ray.bounds)
            candidates = [limit]
            for phase, prefix in enumerate(prefixes):
                index = root_line(prefix, root, domain)
                if index is None:
                    continue
                value = index.at(domain.sample)
                extra = int(phase == 0)
                if value < 1:
                    domain.lower(scale(index, -1))
                elif value > limit.at(domain.sample) + extra:
                    domain.lower(index - limit, extra + 1)
                else:
                    domain.lower(index, 1)
                    domain.lower(limit - index, -extra)
                    candidates.append(index - 1)
            repetitions = domain.minimum(candidates)
            domain.lower(repetitions, 1)
            assert repetitions.at(domain.sample) == original.repetitions
            blocks.append(ParamRepeat(tuple(prefixes), weight, repetitions))
            plain = product(repetitions, weight.base)
            drift = triangular(repetitions)
            for degree in range(3):
                period[degree] += plain[degree] + weight.delta * drift[degree]
            current = tuple(a.base + scale(repetitions + 1, a.delta) for a in start)
            history = []
        if position + 1 < len(discovery["blocks"]):
            forbid_root(current, root, domain)
        else:
            for a, b in zip(current, root):
                domain.equal(a - b)
    return {"status": "certified", "width": width, "sample_mass": mass,
            "modulus": modulus, "residue": domain.residue,
            "quotient_min": domain.low, "quotient_max": domain.high,
            "period_coefficients": period, "guards": domain.guards,
            "blocks": blocks}


def certify(width, mass, max_explicit=10000, max_cycle=256, max_refinements=30):
    if width < 3 or mass < width or max_refinements < 0:
        raise ValueError("width>=3, mass>=width and a nonnegative refinement budget required")
    discovery = accelerated_count(width, mass, max_explicit=max_explicit,
                                  max_cycle=max_cycle, with_blocks=True)
    if discovery["status"] != "exact":
        return {"status": "discovery_limit", "width": width, "sample_mass": mass,
                "discovery_statistics": discovery["statistics"]}
    modulus = 1
    for refinements in range(max_refinements + 1):
        try:
            result = replay(discovery, modulus)
            result["refinements"] = refinements
            result["discovery_statistics"] = discovery["statistics"]
            assert evaluate(result, mass)["period"] == discovery["period"]
            return result
        except Refine as error:
            modulus *= error.factor
        except Unsupported as error:
            return {"status": "unsupported", "width": width, "sample_mass": mass,
                    "reason": str(error), "modulus": modulus}
    return {"status": "refinement_limit", "width": width,
            "sample_mass": mass, "modulus": modulus}


def evaluate(formula, mass):
    if formula["status"] != "certified":
        raise ValueError("a certified formula is required")
    q, remainder = divmod(mass - formula["residue"], formula["modulus"])
    if (remainder or q < formula["quotient_min"] or
            (formula["quotient_max"] is not None and q > formula["quotient_max"])):
        raise ValueError("mass outside the certified parameter chamber")
    c0, c1, c2 = formula["period_coefficients"]
    period = c0 + c1 * q + c2 * q * (q - 1) // 2
    midpoint = None
    if period % 2 == 0:
        remaining = period // 2
        for parameterized in formula["blocks"]:
            block = parameterized.at(q)
            if remaining < block.duration:
                midpoint = block.at(remaining)
                break
            remaining -= block.duration
        assert midpoint is not None
    result = {"period": period, "midpoint": midpoint}
    if mass == formula["width"]:
        epsilon = int(midpoint is not None and midpoint[-1] > 0)
        result.update({"epsilon": epsilon,
                       "pulses": (1 + epsilon) * period - mass + 1})
    return result


def certificate(formula):
    """Export plain integer data for the independent, sample-free checker."""
    if formula["status"] != "certified":
        raise ValueError("a certified formula is required")
    out = {key: formula[key] for key in
           ("width", "modulus", "residue", "quotient_min", "quotient_max",
            "period_coefficients")}
    out["format"] = "weighted-return-certificate-v1"
    out["blocks"] = []
    for block in formula["blocks"]:
        if isinstance(block, ParamSingle):
            out["blocks"].append({"kind": "single",
                                  "state": [a.json() for a in block.state],
                                  "weight": block.weight.json()})
        else:
            def triple(a):
                return [a.base.slope, a.base.offset, a.delta]
            out["blocks"].append({"kind": "repeat",
                                  "repetitions": block.repetitions.json(),
                                  "weight": triple(block.weight),
                                  "prefixes": [[triple(a) for a in prefix]
                                               for prefix in block.prefixes]})
    return out

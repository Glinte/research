"""Large-mass ordinary sweep passages from the composition involution."""

from dataclasses import dataclass

from binary_mass_retiming import injection_power, retiming_word_fast
from orbit_method_scattering import marker_bits
from snaperz import sweep


def _validate(q):
    q = tuple(q)
    if not q or q[0] != 1 or any(type(a) is not int or a < 1 for a in q):
        raise ValueError("expected a positive composition with first part one")
    return q


def complete(q, mass):
    """Y_M(q), of width len(q) + 1."""
    q = _validate(q)
    last = mass - sum(q)
    if type(mass) is not int or last < 1:
        raise ValueError("mass must leave a positive terminal pile")
    return q + (last,)


def reflected(q):
    """Mass-preserving involution L on positive compositions starting at one."""
    q = _validate(q)
    x = retiming_word_fast(q + (1,))
    for _ in q:
        x = sweep(x)
    assert x[0] == x[-1] == 1 and min(x) > 0
    return x[:-1]


@dataclass(frozen=True)
class Passage:
    source: tuple[int, ...]
    partner: tuple[int, ...]
    target: tuple[int, ...]
    marker_time: int
    wait: int

    @property
    def threshold(self):
        return max(sum(self.source), sum(self.partner)) + 1

    def duration(self, mass):
        if type(mass) is not int or mass < self.threshold:
            raise ValueError("the source and partner must leave a positive terminal pile")
        return mass + len(self.source) - 1 + self.wait

    def at(self, mass, phase):
        """Read a state within the passage, charging the short initial scan."""
        if type(phase) is not int or not 0 <= phase <= self.duration(mass):
            raise ValueError("phase outside the passage")
        if phase < self.marker_time:
            x = complete(self.source, mass)
            for _ in range(phase):
                x = sweep(x)
            return x
        x = retiming_word_fast(complete(self.partner, mass))
        t = phase - self.marker_time
        return (x[0] - t,) + injection_power(x[1:], t)


def passage(q):
    """Q=LJ plus the finite stopped-time data certifying its large-mass lift."""
    q = _validate(q)
    times = marker_bits(q)
    partner = (1,) + tuple(b - a for a, b in reversed(list(zip(times, times[1:]))))
    return Passage(q, partner, reflected(partner), times[-1], times[0] - 1)


@dataclass(frozen=True)
class ClosedLap:
    width: int
    steps: tuple[Passage, ...]

    @property
    def threshold(self):
        return max(p.threshold for p in self.steps)

    @property
    def slope(self):
        return len(self.steps)

    @property
    def intercept(self):
        return sum(self.width - 2 + p.wait for p in self.steps)

    def period(self, mass):
        if type(mass) is not int or mass < self.threshold:
            raise ValueError("mass below the certified lap threshold")
        return self.slope * mass + self.intercept

    def root_state(self, mass, time):
        """Read the actual packed-root orbit at an arbitrary integer time."""
        if type(time) is not int:
            raise ValueError("time must be an integer")
        t = (time - mass + 1) % self.period(mass)
        for p in self.steps:
            length = p.duration(mass)
            if t < length:
                return p.at(mass, t)
            t -= length
        raise AssertionError("lap lengths disagree")

    def midpoint(self, mass):
        """Ordinary final coordinate at the midpoint, or zero at odd period."""
        period = self.period(mass)
        return 0 if period % 2 else self.root_state(mass, period // 2)[-1]


def find_lap(width, limit):
    """Search up to limit composition steps. None is inconclusive."""
    if type(width) is not int or width < 2:
        raise ValueError("expected an ordinary width of at least two")
    if type(limit) is not int or limit < 0:
        raise ValueError("expected a nonnegative composition-step limit")
    q = start = (1,) * (width - 1)
    steps = []
    for _ in range(limit):
        p = passage(q)
        steps.append(p)
        q = p.target
        if q == start:
            return ClosedLap(width, tuple(steps))
    return None

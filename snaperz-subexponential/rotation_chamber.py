"""Exact clocks and powers in a closed high-mass rotation chamber.

At physical width N=r+1, the head-one section is (1,z).  The chamber
has z[:r-1]>=r-1 and z[-1]>=0.  Its shifted word is
u=(z[0]-r+1,...,z[r-2]-r+1,z[-1]); return rotates u left and costs
r+u[0] sweeps.  No orbit catalogue or elapsed-time loop is used.
"""

from bisect import bisect_right
from collections import Counter
from math import comb, gcd

from binary_mass_retiming import injection_power
from snaperz import sweep


def _word(values):
    x = tuple(values)
    if not x or any(type(a) is not int or a < 0 for a in x):
        raise ValueError('a nonempty nonnegative integer word is required')
    return x


def _inject(x, count, work):
    local = Counter()
    result = injection_power(x, count, local)
    work['local_gates'] += local.pop('retiming_gate_evaluations', 0)
    work.update(local)
    return result


def _rotate(x, k):
    return x[k:] + x[:k]


def _section(word):
    r = len(word)
    return (1,) + tuple(a+r-1 for a in word[:-1]) + (word[-1],)


def _visits(word, duration):
    """Terminal occupancy equals one at these finitely many excursion times."""
    r, last = len(word), word[-1]
    times = []
    if last == 1:
        times.append(0)
    if r >= 3 and last == 0:
        times.append(1)
    if r >= 2 and last + r - 2 == 1:
        times.append(r-1)
    times.append(r+1)
    return sum(t < duration for t in times)


class RotationChamber:
    """One ordinary orbit, described by a nonnegative necklace of length r.

    State times use the lexicographically least rotation as phase zero.
    Constructing or locating an orbit takes polynomial work in width and
    binary mass.  The full physical period is never traversed.
    """

    def __init__(self, word, work=None):
        word = _word(word)
        self.work = Counter() if work is None else work
        self.r = len(word)
        self.word = min(_rotate(word, j) for j in range(self.r))
        self.work['rotation_coordinates'] += self.r * self.r
        self.section_period = next(d for d in range(1, self.r+1)
                                   if self.r % d == 0
                                   and self.word == self.word[:d] * (self.r//d))
        self.mass = 1 + (self.r-1)**2 + sum(word)
        self.clocks, self.visit_counts = [0], [0]
        for j in range(self.section_period):
            rotated = _rotate(self.word, j)
            duration = self.r + rotated[0]
            self.clocks.append(self.clocks[-1] + duration)
            self.visit_counts.append(self.visit_counts[-1] + _visits(rotated, duration))
        self.period = self.clocks[-1]
        self.terminal_visits_per_period = self.visit_counts[-1]
        self.work['section_records'] += self.section_period

    @classmethod
    def locate(cls, state, work=None):
        """Return (orbit, phase), or reject a state outside the chamber union."""
        x = _word(state)
        if len(x) < 2 or x[0] == 0:
            raise ValueError('width at least two and a positive head required')
        work = Counter() if work is None else work
        distance = x[0]-1
        z = _inject(x[1:], distance, work)
        r = len(z)
        if any(a < r-1 for a in z[:-1]):
            raise ValueError('state is outside the rotation chamber')
        word = tuple(a-r+1 for a in z[:-1]) + (z[-1],)
        orbit = cls(word, work)
        j = next(j for j in range(orbit.section_period)
                 if _rotate(orbit.word, j) == word)
        return orbit, (orbit.clocks[j] - distance) % orbit.period

    def state_at(self, time):
        if type(time) is not int:
            raise ValueError('integer time required')
        time %= self.period
        j = bisect_right(self.clocks, time)-1
        within = time-self.clocks[j]
        x = _section(_rotate(self.word, j))
        if within == 0:
            return x
        x = sweep(x)
        self.work['ordinary_sweeps'] += 1
        self.work['local_gates'] += self.r
        tail = _inject(x[1:], within-1, self.work)
        return (x[0]-within+1,) + tail

    def _count_before(self, time):
        laps, residual = divmod(time, self.period)
        j = bisect_right(self.clocks, residual)-1
        return (laps*self.terminal_visits_per_period + self.visit_counts[j]
                + _visits(_rotate(self.word, j), residual-self.clocks[j]))

    def terminal_visits(self, start, duration):
        """Count terminal-one states at times start,...,start+duration-1."""
        if type(start) is not int or type(duration) is not int or duration < 0:
            raise ValueError('integer start and nonnegative integer duration required')
        start %= self.period
        return self._count_before(start+duration)-self._count_before(start)


def advance(state, duration, work=None):
    if type(duration) is not int or duration < 0:
        raise ValueError('nonnegative integer duration required')
    orbit, phase = RotationChamber.locate(state, work)
    return dict(endpoint=orbit.state_at(phase+duration), elapsed=duration,
                terminal_visits=orbit.terminal_visits(phase, duration),
                period=orbit.period, section_period=orbit.section_period)


def orbit_shift(source, target, work=None):
    """Least forward connecting time, or None for two different chamber orbits."""
    first, a = RotationChamber.locate(source, work)
    second, b = RotationChamber.locate(target, work)
    if first.word != second.word:
        return None
    return (b-a) % first.period


def _divisors(n):
    return [d for d in range(1, n+1) if n % d == 0]


def _phi(n):
    return sum(gcd(j, n) == 1 for j in range(1, n+1))


def _mobius(n):
    answer, p = 1, 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            answer = -answer
            if n % p == 0:
                return 0
        while n % p == 0:
            n //= p
        p += 1
    return -answer if n > 1 else answer


def chamber_census(width, mass):
    """Exact state/cycle counts and period distribution without enumeration.

    Width is an explicit spatial dimension; mass is binary encoded.
    Elementary divisor loops are polynomial in width, not binary width.
    """
    if (type(width) is not int or width < 2
            or type(mass) is not int or mass < 0):
        raise ValueError('integer width >=2 and nonnegative integer mass required')
    r = width-1
    surplus = mass-1-(r-1)**2
    if surplus < 0:
        return dict(section_states=0, states=0, cycles=0, reversible_cycles=0,
                    exchanged_cycle_pairs=0, period_counts={})
    section_states = comb(surplus+r-1, r-1)
    cycles = sum(_phi(d)*comb(surplus//d+r//d-1, r//d-1)
                 for d in _divisors(gcd(r, surplus))) // r
    reversible = comb(surplus//2+r//2, r//2)
    period_counts = {}
    for d in _divisors(r):
        repeats = r//d
        if surplus % repeats:
            continue
        small_mass = surplus//repeats
        primitive = sum(_mobius(e)*comb(small_mass//e+d//e-1, d//e-1)
                        for e in _divisors(gcd(d, small_mass)))
        if primitive:
            period = d*r+small_mass
            period_counts[period] = primitive//d
    states = (mass+2*r-2)*section_states//r
    assert sum(period_counts.values()) == cycles
    assert sum(p*c for p, c in period_counts.items()) == states
    assert (cycles-reversible) % 2 == 0
    return dict(section_states=section_states, states=states, cycles=cycles,
                reversible_cycles=reversible, exchanged_cycle_pairs=(cycles-reversible)//2,
                period_counts=period_counts)

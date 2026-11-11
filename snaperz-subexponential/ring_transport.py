"""Rigidly moving zeros: exact ring periods, powers, and one-visit counts.

See ring-transport.md. This sector does not contain the subcritical ring
embedding of the canonical Catalan orbit. No orbit catalogue is constructed.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from math import comb, gcd

from ring_dynamics import occupancy
from ring_spatial_basin import least_rotation, primitive_word


def rigid_zero_certificate(state, work=None):
    """Recognize the full sector whose zero set shifts left at every step.

    Outside the sector, failure_clock is the first failed shift, not a
    claim that the state can never enter the sector later.
    """
    x = occupancy(state)
    if work is None:
        work = Counter()
    n = len(x)
    zeros = [i for i, a in enumerate(x) if a == 0]
    work['recognition_coordinates'] += n
    if not zeros or len(zeros) == n:
        return dict(status='fixed', period=1)
    for j, i in enumerate(zeros):
        distance = (zeros[(j + 1) % len(zeros)] - i) % n or n
        work['zero_gap_checks'] += 1
        if distance < 3:
            return dict(status='outside', failure_clock=1)
    # A singleton not immediately following a zero carries the bad label 1.
    # It stays put until the nearest zero on its right reaches it.
    failure, right = None, zeros[0] + n
    for i in range(n - 1, -1, -1):
        work['failure_scan_coordinates'] += 1
        if x[i] == 0:
            right = i
        elif x[i] == 1 and x[(i - 1) % n] != 0:
            delay = right - i
            failure = delay if failure is None else min(failure, delay)
    if failure is not None:
        return dict(status='outside', failure_clock=failure)
    return dict(status='transport', zeros=len(zeros))


@dataclass
class Transport:
    state: tuple
    holes: tuple
    cargo: tuple
    prefix: tuple
    period: int
    hole_period: int
    cargo_period: int
    progressions: list
    lookup: list
    work: Counter

    @property
    def width(self):
        return len(self.state)

    @property
    def zeros(self):
        return self.prefix[-1]

    def _crossings(self, time):
        q, r = divmod(time, self.width)
        return q * self.zeros + self.prefix[r]

    def _holes_between(self, start, length):
        end = start + length
        if end <= self.width:
            return self.prefix[end] - self.prefix[start]
        return self.zeros - self.prefix[start] + self.prefix[end - self.width]

    def _index(self, phase, cell):
        rank = cell - self._holes_between(phase % self.width, cell)
        return (rank - self._crossings(phase)) % len(self.cargo)

    def _count(self, index, length):
        cycle, phase = self.lookup[index]
        prefix, _ = self.progressions[cycle]
        size = (len(prefix) - 1) // 2
        q, r = divmod(length, size)
        self.work['progression_queries'] += 1
        return q * prefix[size] + prefix[phase + r] - prefix[phase]

    def power(self, time, *, observed=None):
        """Endpoint and visits at times 1..time; observed defaults to last cell."""
        if type(time) is not int or time < 0:
            raise ValueError('nonnegative integer time required')
        n, k = self.width, self.zeros
        if observed is None:
            observed = n - 1
        if type(observed) is not int or not 0 <= observed < n:
            raise ValueError('observed cell must be an in-range integer')
        self.work['time_bits_read'] += max(1, time.bit_length())
        if k in (0, n):
            count = time * (self.state[observed] == 1)
            return dict(endpoint=self.state, clock=time, period=1,
                        observed_one_visits=count, parity=count % 2)
        phase, shift = time % n, self._crossings(time)
        result, rank = [], 0
        for i in range(n):
            if self.holes[(i + phase) % n]:
                result.append(0)
            else:
                label = self.cargo[(rank - shift) % len(self.cargo)]
                result.append(label - self.holes[(i + phase - 1) % n])
                rank += 1
            self.work['endpoint_coordinates'] += 1
        count = 0
        for r in range(1, min(time, n) + 1):
            self.work['observation_phase_checks'] += 1
            if self.holes[(observed - 1 + r) % n]:
                count += self._count(self._index(r, observed), (time - r) // n + 1)
        return dict(endpoint=tuple(result), clock=time, period=self.period,
                    observed_one_visits=count, parity=count % 2)

    def first_one(self, *, observed=None):
        """First positive visit to occupancy one, or None if it never occurs."""
        n, k = self.width, self.zeros
        if observed is None:
            observed = n - 1
        if type(observed) is not int or not 0 <= observed < n:
            raise ValueError('observed cell must be an in-range integer')
        if k in (0, n):
            return 1 if self.state[observed] == 1 else None
        first = None
        for r in range(1, n + 1):
            self.work['first_visit_phase_checks'] += 1
            if not self.holes[(observed - 1 + r) % n]:
                continue
            cycle, phase = self.lookup[self._index(r, observed)]
            _, following = self.progressions[cycle]
            delay = following[phase]
            if delay is not None:
                time = r + n * delay
                first = time if first is None else min(first, time)
        return first

    def mean_flux(self):
        """Time and space average of the specified ring flux, exactly."""
        n, k = self.width, self.zeros
        if k == 0:
            return Fraction(-1)
        if k == n:
            return Fraction(0)
        return Fraction(k * (sum(self.state) + k) - (n - k) ** 2,
                        n * (n - k))

    def time_to(self, target):
        """Least nonnegative orbit time, or None; no trajectory enumeration."""
        target = occupancy(target)
        n, k = self.width, self.zeros
        self.work['membership_coordinates'] += len(target)
        if len(target) != n:
            return None
        if k in (0, n):
            return 0 if target == self.state else None
        holes = tuple(int(a == 0) for a in target)
        if sum(holes) != k:
            return None
        cargo = tuple(a + holes[(i - 1) % n] for i, a in enumerate(target) if a)

        def left_shift(source, dest, period):
            sx, rx = least_rotation(source, self.work)
            sy, ry = least_rotation(dest, self.work)
            self.work['necklace_comparison_coordinates'] += len(source)
            return (rx - ry) % period if sx == sy else None

        r = left_shift(self.holes, holes, self.hole_period)
        s = left_shift(self.cargo, cargo, self.cargo_period)
        if r is None or s is None:
            return None
        h = k * self.hole_period // n
        d, wanted = self.cargo_period, (-s - self._crossings(r)) % self.cargo_period
        g = gcd(h, d)
        if wanted % g:
            return None
        modulus = d // g
        q = 0 if modulus == 1 else (wanted // g) * pow(h // g, -1, modulus) % modulus
        self.work['membership_congruences'] += 1
        return r + self.hole_period * q


def compile_transport(state, work=None):
    """Linear coordinate work/storage; None means outside the rigid sector."""
    x = occupancy(state)
    if work is None:
        work = Counter()
    if rigid_zero_certificate(x, work)['status'] == 'outside':
        return None
    n = len(x)
    holes = tuple(int(a == 0) for a in x)
    prefix = [0]
    for h in holes:
        prefix.append(prefix[-1] + h)
    k = prefix[-1]
    cargo = tuple(a + holes[(i - 1) % n] for i, a in enumerate(x) if a)
    work['encoded_coordinates'] += n
    if k in (0, n):
        return Transport(x, holes, cargo, tuple(prefix), 1, 1, 1, [], [], work)
    p, d = len(primitive_word(holes, work)), len(primitive_word(cargo, work))
    h = k * p // n
    period = p * d // gcd(d, h)
    m, progressions = len(cargo), []
    lookup = [None] * len(cargo)
    for start in range(gcd(m, k)):
        indices, i = [], start
        while True:
            lookup[i] = (len(progressions), len(indices))
            indices.append(i)
            i = (i - k) % m
            if i == start:
                break
        flags = [int(cargo[i] == 2) for i in indices]
        counts = [0]
        for flag in flags * 2:
            counts.append(counts[-1] + flag)
        size, next_index = len(flags), None
        following = [None] * len(flags)
        for j in range(2 * size - 1, -1, -1):
            if flags[j % size]:
                next_index = j
            if j < size and next_index is not None:
                following[j] = next_index - j
        progressions.append((counts, following))
        work['progression_entries'] += size
        work['progression_prefix_additions'] += 2 * size
        work['next_visit_entries'] += 2 * size
    return Transport(x, holes, cargo, tuple(prefix), period, p, d,
                     progressions, lookup, work)


def sector_count(width, mass, zeros):
    """Exact number of rigid-sector states with the specified mass and zeros."""
    if (type(width) is not int or width < 1 or type(mass) is not int or mass < 0
            or type(zeros) is not int or not 0 <= zeros <= width):
        raise ValueError('positive width, nonnegative mass, and 0 <= zeros <= width required')
    if zeros == 0:
        return comb(mass - 1, width - 1) if mass >= width else 0
    if zeros == width:
        return int(mass == 0)
    extra, cargo = mass - 2 * width + 3 * zeros, width - zeros
    if 3 * zeros > width or extra < 0:
        return 0
    placements = width * comb(width - 2 * zeros - 1, zeros - 1) // zeros
    return placements * comb(extra + cargo - 1, cargo - 1)

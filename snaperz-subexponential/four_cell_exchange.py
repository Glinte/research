"""Complete exchange dynamics through width four, at binary mass and time.

Every four-cell cycle is short (at most nine states), an embedded pair
sweep, or one explicit cyclic counter. The theorem in four-cell-exchange.md
justifies the bounded entrance search; no mass-sized orbit is traversed.
"""

from bisect import bisect_right
from collections import Counter
from math import comb

from arithmetic_return_family import exchange
from binary_exchange_inverse import positive_word


def _step(x, work):
    local = Counter()
    y = exchange(x, local)
    work['exchange_calls'] += 1
    work['local_gates'] += local['gate_evaluations']
    work['injection_sweeps'] += local['injection_sweeps']
    return y


def _necklaces(width, mass):
    """Primitive rotation periods of nonnegative words of fixed tiny width."""
    result = {}
    if mass < 0:
        return result
    for d in range(1, width + 1):
        if width % d or mass % (width // d):
            continue
        total = comb(mass // (width // d) + d - 1, d - 1)
        total -= sum(k * count for k, count in result.items() if d % k == 0)
        if total:
            result[d] = total // d
    return result


def period_census(width, mass):
    """Exact exchange cycle counts on positive-head words, 1<=width<=4."""
    if (type(width) is not int or not 1 <= width <= 4
            or type(mass) is not int or mass < 1):
        raise ValueError('width one through four and positive integer mass required')
    if width == 1:
        return {1: 1}
    if width == 2:
        return dict(+Counter({1: int(mass % 2 == 1), 2: mass // 2}))
    if width == 3:
        result = Counter({1: 1})
        if mass >= 2:
            result[2] += int(mass % 2 == 0)
            result[4] += (mass - 1) // 2
        result.update(_necklaces(3, mass - 3))
        return dict(+result)
    result = Counter({1: 1})
    if mass >= 2:
        result[mass - 1] += 1
        result[2] += 1
        result[8] += (mass - 2) // 2
    if mass >= 3:
        result[1] += 1
        result[4] += int(mass % 2 == 1)
    if mass >= 4:
        result[4 * mass - 14] += 1
        result[3] += mass - 3
    if mass >= 5:
        result[3] += int((mass - 5) % 2 == 0)
        result[6] += (mass - 4) // 2
    for d, count in _necklaces(3, mass - 6).items():
        for factor in (1, 2, 3):
            result[factor * d] += count
    result.update(_necklaces(4, mass - 7))
    return dict(+result)


class ExchangeOrbit:
    """Canonical address, powers and two exact additive observations.

    Time is the number of E applications. The separate exchange clock is
    the sum of input heads (injection counts); it is not an ordinary sweep
    clock without a further physical reduction. Terminal counts observe
    x[-1]==1 at E-input states only.
    """

    def __init__(self, state, work=None):
        x = positive_word(state)
        if len(x) > 4:
            raise ValueError('at most four coordinates required')
        self.work = Counter() if work is None else work
        self.width, self.mass = len(x), sum(x)
        current, seen = x, []
        for distance in range(10):
            if self.width == 4 and current[:2] == (1, 0) and current[2] > 0:
                self.mode = 'pair'
                self.period = self.mass - 1
                self.clock_period = self.period
                self.events = (1,) if self.period >= 2 else ()
                self.key = ('exchange_pair', self.mass)
                self.phase = (current[-1] - distance) % self.period
                return
            if (self.width == 4 and current[0] == 1 and current[1] >= 2
                    and current[2] in (1, 2)):
                self.mode = 'counter'
                self.period = 4 * self.mass - 14
                self.clock_period = self.mass**2 - 12
                self.events = tuple(sorted(
                    ([3, 4 * (self.mass - 5)] if self.mass >= 5 else [])
                    + ([6] if self.mass >= 6 else [])))
                self.key = ('exchange_counter', self.mass)
                phase = (4 * (current[1] - 2) if current[2] == 1
                         else 4 * current[3] + 2)
                self.phase = (phase - distance) % self.period
                return
            if distance and current == x:
                self.mode = 'short'
                pivot = min(range(distance), key=seen.__getitem__)
                self.states = tuple(seen[pivot:] + seen[:pivot])
                self.period = distance
                self.phase = (-pivot) % distance
                self.key = ('exchange_short', self.states[0])
                self.clocks = [0]
                for y in self.states:
                    self.clocks.append(self.clocks[-1] + y[0])
                self.clock_period = self.clocks[-1]
                self.events = tuple(i for i, y in enumerate(self.states) if y[-1] == 1)
                self.work['stored_short_states'] += distance
                return
            if distance < 9:
                seen.append(current)
                current = _step(current, self.work)
        raise AssertionError('four-cell exchange classification failed')

    def state_at(self, time):
        if type(time) is not int:
            raise ValueError('integer exchange time required')
        self.work['state_queries'] += 1
        time %= self.period
        if self.mode == 'short':
            return self.states[time]
        if self.mode == 'pair':
            return (1, 0, self.period - time, time)
        j, offset = divmod(time, 4)
        b, d = j + 2, self.mass - 4 - j
        return ((1, b, 1, d), (b + 1, 0, d + 1, 0),
                (1, d + 1, 2, b - 2), (d + 2, 0, 1, b - 1))[offset]

    def clock_before(self, time):
        """Periodic signed extension of the cumulative input-head sum."""
        if type(time) is not int:
            raise ValueError('integer exchange time required')
        self.work['clock_queries'] += 1
        laps, t = divmod(time, self.period)
        if self.mode == 'short':
            prefix = self.clocks[t]
        elif self.mode == 'pair':
            prefix = t
        else:
            j, offset = divmod(t, 4)
            b = j + 2
            prefix = j * (self.mass + 3) + (0, 1, b + 2, b + 3)[offset]
        return laps * self.clock_period + prefix

    def visits_before(self, time):
        if type(time) is not int:
            raise ValueError('integer exchange time required')
        self.work['observation_queries'] += 1
        laps, t = divmod(time, self.period)
        return laps * len(self.events) + bisect_right(self.events, t - 1)

    def interval(self, start, duration):
        if (type(start) is not int or type(duration) is not int or duration < 0):
            raise ValueError('integer start and nonnegative integer duration required')
        visits = self.visits_before(start + duration) - self.visits_before(start)
        return dict(endpoint=self.state_at(start + duration), elapsed=duration,
                    exchange_clock=self.clock_before(start + duration) - self.clock_before(start),
                    terminal_visits=visits, terminal_parity=visits % 2)

    def locate_clock(self, clock):
        """Find t and 0<=offset<head(E^t x) with clock_before(t)+offset=clock.

        This inverts the exchange clock in canonical phase. It does not
        reconstruct a state inside an injection sweep.
        """
        if type(clock) is not int:
            raise ValueError('integer exchange clock required')
        self.work['clock_inversions'] += 1
        laps, residual = divmod(clock, self.clock_period)
        if self.mode == 'pair':
            t, offset = residual, 0
        elif self.mode == 'short':
            t = bisect_right(self.clocks, residual) - 1
            offset = residual - self.clocks[t]
        else:
            j, local = divmod(residual, self.mass + 3)
            b = j + 2
            prefixes = (0, 1, self.mass) if j == self.mass - 4 else (0, 1, b + 2, b + 3, self.mass + 3)
            phase = bisect_right(prefixes, local) - 1
            t, offset = 4 * j + phase, local - prefixes[phase]
        return laps * self.period + t, offset


def advance(state, duration, work=None):
    orbit = ExchangeOrbit(state, work)
    return orbit.interval(orbit.phase, duration)


def orbit_shift(source, target, work=None):
    left, right = ExchangeOrbit(source, work), ExchangeOrbit(target, work)
    return None if left.key != right.key else (right.phase - left.phase) % left.period

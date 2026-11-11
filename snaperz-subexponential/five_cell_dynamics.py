"""Complete ordinary dynamics through width five at binary mass and time.

The unbounded head-one section cycles are two smaller embedded systems
and the previously solved quadratic family. Every remaining section
cycle has at most six states; five_cell_certificate proves coverage.
"""

from bisect import bisect_right
from collections import Counter
from math import gcd

from four_cell_dynamics import (FourCellOrbit, checked_word, inject,
                                section_at, section_prefix, section_return)
from quadratic_five_cell import QuadraticFiveOrbit


class FiveCellOrbit:
    def __init__(self, state, work=None):
        x = checked_word(state)
        if len(x) > 5:
            raise ValueError('at most five coordinates required')
        self.work = Counter() if work is None else work
        self.width = len(x)
        self.prefix = ()
        if len(x) <= 4 or x[0] == 0:
            if len(x) == 5:
                self.prefix, x = (0,), x[1:]
            self._delegate(FourCellOrbit(x, self.work), 'lower')
            return
        distance = x[0] - 1
        z = inject(x[1:], distance, self.work)
        if z[0] == 0:
            self.prefix = (1, 0)
            self._delegate(FourCellOrbit(z[1:], self.work), 'zero')
            self.phase = (self.phase - distance) % self.period
            return
        if z[:2] == (1, 0):
            self._pair(z[2], z[3], distance)
            return
        tails, current, elapsed = [], z, distance
        for step in range(7):
            if step and current == z:
                self._short(tails, distance)
                return
            if current[0] == 1 and current[1] >= 2 and current[2] == 1:
                self._delegate(QuadraticFiveOrbit(current[1], current[3], self.work),
                               'quadratic')
                self.phase = (self.phase - elapsed) % self.period
                return
            if step < 6:
                tails.append(current)
                current, duration = section_return(current, self.work)
                elapsed += duration
        raise AssertionError('five-cell section classification failed')

    def _delegate(self, orbit, name):
        self.mode, self.delegate = 'delegate', orbit
        self.period, self.phase = orbit.period, orbit.phase
        self.key = (name, self.prefix, orbit.key)

    def _pair(self, c, d, distance):
        self.mode = 'pair'
        self.pair_mass = c + d
        if c == 0:
            self.pair_fixed = (0, d)
            self.residue, self.period, section_phase = 0, 2, 0
            self.key = ('pair_fixed', d)
        else:
            self.pair_fixed = None
            divisor = gcd(2, self.pair_mass)
            length = self.pair_mass // divisor
            self.residue = d % divisor
            index = (((d - self.residue) // divisor)
                     * pow(2 // divisor, -1, length)) % length if length > 1 else 0
            self.period, section_phase = 2 * length, 2 * index
            self.key = ('pair', self.pair_mass, self.residue)
        self.phase = (section_phase - distance) % self.period

    def _short(self, tails, distance):
        pivot = min(range(len(tails)), key=tails.__getitem__)
        self.tails = tails[pivot:] + tails[:pivot]
        self.clocks, self.counts = [0], [0]
        for tail in self.tails:
            duration = tail[0] + 1
            self.clocks.append(self.clocks[-1] + duration)
            self.counts.append(self.counts[-1] + section_prefix(tail, duration, self.work))
        self.mode, self.period = 'short', self.clocks[-1]
        self.phase = (self.clocks[(-pivot) % len(tails)] - distance) % self.period
        self.key = ('short', self.tails[0])
        self.work['stored_section_states'] += len(tails)

    def state_at(self, time):
        if type(time) is not int:
            raise ValueError('integer time required')
        time %= self.period
        if self.mode == 'delegate':
            return self.prefix + self.delegate.state_at(time)
        if self.mode == 'pair':
            prefix = (1, 1, 0) if time % 2 == 0 else (2, 0, 0)
            if self.pair_fixed is not None:
                return prefix + self.pair_fixed
            index = (self.residue + time) % self.pair_mass
            return prefix + (self.pair_mass - index, index)
        index = bisect_right(self.clocks, time) - 1
        return section_at(self.tails[index], time - self.clocks[index], self.work)

    def _before(self, time):
        if self.mode == 'pair':
            if self.pair_fixed is not None:
                return time * int(self.pair_fixed[-1] == 1)
            if self.pair_mass == 1:
                return 0
            first = (1 - self.residue) % self.pair_mass
            return (time + self.pair_mass - 1 - first) // self.pair_mass
        laps, remainder = divmod(time, self.period)
        index = bisect_right(self.clocks, remainder) - 1
        return (laps * self.counts[-1] + self.counts[index]
                + section_prefix(self.tails[index], remainder - self.clocks[index], self.work))

    def terminal_visits(self, start, duration):
        if type(start) is not int or type(duration) is not int or duration < 0:
            raise ValueError('integer start and nonnegative duration required')
        if self.mode == 'delegate':
            return self.delegate.terminal_visits(start, duration)
        start %= self.period
        return self._before(start + duration) - self._before(start)


def advance(state, duration, work=None):
    if type(duration) is not int or duration < 0:
        raise ValueError('nonnegative integer duration required')
    orbit = FiveCellOrbit(state, work)
    return dict(endpoint=orbit.state_at(orbit.phase + duration), elapsed=duration,
                terminal_visits=orbit.terminal_visits(orbit.phase, duration),
                period=orbit.period)


def orbit_shift(source, target, work=None):
    first, second = FiveCellOrbit(source, work), FiveCellOrbit(target, work)
    return ((second.phase - first.phase) % first.period
            if first.key == second.key else None)


def maximum_period(mass):
    """Maximum ordinary primitive period over all width-five mass-M states."""
    if type(mass) is not int or mass < 0:
        raise ValueError('nonnegative integer mass required')
    if mass < 6:
        return (1, 1, 2, 5, 6, 13)[mass]
    if mass % 2:
        return mass * mass + mass - 19
    return (mass * mass + 2 * mass - 14) // 2

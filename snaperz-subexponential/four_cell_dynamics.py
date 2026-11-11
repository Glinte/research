"""Complete exact ordinary dynamics through width four, at binary mass/time.

The positive-head section has at most four returns, except for a directly
encoded two-cell cycle. Shared section helpers also support larger-width
return constructions; they never iterate an unbounded injection count.
"""

from bisect import bisect_right
from collections import Counter

from binary_mass_retiming import injection_power
from rotation_chamber import chamber_census
from snaperz import sweep


def checked_word(values):
    x = tuple(values)
    if any(type(a) is not int or a < 0 for a in x):
        raise ValueError('nonnegative integer occupancies required')
    return x


def inject(x, count, work):
    local = Counter()
    result = injection_power(x, count, local)
    work['local_gates'] += local.pop('retiming_gate_evaluations', 0)
    work.update(local)
    return result


def ordinary(x, work):
    work['ordinary_sweeps'] += 1
    work['local_gates'] += max(0, len(x)-1)
    return sweep(x)


def section_return(z, work):
    """Head-one first return (1,z), with exact physical duration."""
    work['section_returns'] += 1
    return inject(ordinary((0,)+z[1:], work), z[0], work), z[0]+1


def section_at(z, time, work):
    """State at 0<=time<z[0]+1 within one physical excursion."""
    if type(time) is not int or not 0 <= time < z[0]+1:
        raise ValueError('time outside the head-one excursion')
    if time == 0:
        return (1,)+z
    x = ordinary((1,)+z, work)
    return (x[0]-time+1,) + inject(x[1:], time-1, work)


def section_prefix(z, duration, work):
    """Terminal-one count in the first duration pre-sweep states.

    After r=len(z) ticks, the tail's last coordinate is zero; later
    injections increase it by one. Only the first r states and the
    single possible late visit at time r+1 need examination.
    """
    if type(duration) is not int or not 0 <= duration <= z[0]+1:
        raise ValueError('duration outside the head-one excursion')
    x, total = (1,)+z, 0
    for j in range(min(duration, len(z))):
        total += x[-1] == 1
        if j+1 < min(duration, len(z)):
            x = ordinary(x, work)
    return total + int(duration > len(z)+1)


class FourCellOrbit:
    """Canonical orbit name and phase for every state of width at most four."""

    def __init__(self, state, work=None):
        x = checked_word(state)
        if len(x) > 4:
            raise ValueError('at most four coordinates required')
        self.work = Counter() if work is None else work
        self.width = len(x)
        first = next((i for i,a in enumerate(x) if a), len(x))
        self.prefix = (0,)*first
        y = x[first:]
        if len(y) <= 1:
            self._fixed(x)
            return
        distance = y[0]-1
        z = inject(y[1:], distance, self.work)
        if len(z) >= 2 and z[0] == 0:
            assert distance == 0
            if len(z) == 2 or z[1] == 0:
                self._fixed(x)
                return
            self.mode, self.period = 'pair', z[1]+z[2]
            self.prefix += (1,0)
            self.phase = z[2]
            self.key = ('pair', self.prefix, self.period)
            return
        tails, current = [], z
        for _ in range(4):
            tails.append(current)
            current, _ = section_return(current, self.work)
            if current == z:
                break
        else:
            raise AssertionError('four-cell section classification failed')
        pivot = min(range(len(tails)), key=tails.__getitem__)
        self.tails = tails[pivot:]+tails[:pivot]
        self.clocks, self.counts = [0], [0]
        for tail in self.tails:
            duration = tail[0]+1
            self.clocks.append(self.clocks[-1]+duration)
            self.counts.append(self.counts[-1]+section_prefix(tail, duration, self.work))
        self.mode, self.period = 'section', self.clocks[-1]
        index = self.tails.index(z)
        self.phase = (self.clocks[index]-distance) % self.period
        self.key = ('section', self.prefix, self.tails[0])
        self.work['stored_section_states'] += len(self.tails)

    def _fixed(self, x):
        self.mode, self.fixed = 'fixed', x
        self.period, self.phase = 1, 0
        self.key = ('fixed', x)

    def state_at(self, time):
        if type(time) is not int:
            raise ValueError('integer time required')
        time %= self.period
        if self.mode == 'fixed':
            return self.fixed
        if self.mode == 'pair':
            return self.prefix+(self.period-time,time)
        j = bisect_right(self.clocks, time)-1
        return self.prefix+section_at(self.tails[j], time-self.clocks[j], self.work)

    def _before(self, time):
        if self.mode == 'fixed':
            return time*int(bool(self.fixed) and self.fixed[-1] == 1)
        if self.mode == 'pair':
            return (time+self.period-2)//self.period if self.period >= 2 else 0
        laps, residual = divmod(time, self.period)
        j = bisect_right(self.clocks, residual)-1
        return laps*self.counts[-1]+self.counts[j]+section_prefix(
            self.tails[j], residual-self.clocks[j], self.work)

    def terminal_visits(self, start, duration):
        if type(start) is not int or type(duration) is not int or duration < 0:
            raise ValueError('integer start and nonnegative duration required')
        start %= self.period
        return self._before(start+duration)-self._before(start)


def advance(state, duration, work=None):
    if type(duration) is not int or duration < 0:
        raise ValueError('nonnegative integer duration required')
    orbit = FourCellOrbit(state, work)
    return dict(endpoint=orbit.state_at(orbit.phase+duration), elapsed=duration,
                terminal_visits=orbit.terminal_visits(orbit.phase, duration),
                period=orbit.period)


def orbit_shift(source, target, work=None):
    first, second = FourCellOrbit(source, work), FourCellOrbit(target, work)
    return ((second.phase-first.phase) % first.period
            if first.key == second.key else None)


def period_census(width, mass):
    """Primitive period -> number of cycles, with O(1) binary arithmetic."""
    if (type(width) is not int or not 0 <= width <= 4
            or type(mass) is not int or mass < 0):
        raise ValueError('width in 0..4 and nonnegative integer mass required')
    if width == 0:
        return {1: 1} if mass == 0 else {}
    if mass == 0 or width == 1:
        return {1: 1}
    result = Counter(period_census(width-1, mass))
    if width == 2:
        result[mass] += 1
    elif width == 3:
        result[1] += 1
        result.update(chamber_census(3, mass)['period_counts'])
    else:
        result.update(period_census(2, mass-1))
        if mass >= 2:
            result[2] += 1
        if mass >= 3:
            result[mass+2] += 1
        if mass >= 4:
            surplus = mass-4
            fixed = int(surplus % 2 == 0)
            for offset in (3,5):
                result[surplus+2*offset] += (surplus+1-fixed)//2
                if fixed:
                    result[surplus//2+offset] += 1
        result.update(chamber_census(4, mass)['period_counts'])
    return dict(+result)

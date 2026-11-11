"""An exact modular first return with quadratic five-cell periods.

P(a,b)=(1,1,a,1,b), a>=2,b>=0.  Its first-return index j=a-2
advances by two modulo a+b-1.  Only two residues have exceptional
clock weights; at most four residues affect terminal-one counts.
"""

from collections import Counter
from math import gcd

from four_cell_dynamics import (checked_word, inject, section_at,
                                section_prefix, section_return)


def _parameters(a,b):
    if type(a) is not int or type(b) is not int or a < 2 or b < 0:
        raise ValueError('integers a>=2 and b>=0 required')


def macro_summary(a,b):
    _parameters(a,b)
    if b >= 2:
        target, duration, returns = (a+2,b-2), a+b+7, 4
        visits = 2 if b <= 3 else 3
    elif b == 1:
        target, duration, returns = (2,a-1), 2*a+13, 6
        visits = 3 if a == 2 else 4
    elif a >= 3:
        target, duration, returns = (3,a-3), a+3, 2
        visits = 2 if a <= 4 else 3
    else:
        target, duration, returns, visits = (2,0), 11, 4, 2
    return dict(endpoint=(1,1,target[0],1,target[1]), elapsed=duration,
                head_one_returns=returns, terminal_visits=visits)


class QuadraticFiveOrbit:
    def __init__(self, a, b, work=None):
        _parameters(a,b)
        self.work = Counter() if work is None else work
        self.s, self.mass = a+b, a+b+3
        self.q = self.s-1
        self.g = gcd(2,self.q)
        self.length = self.q//self.g
        self.residue = (a-2) % self.g
        self.inverse = pow(2//self.g,-1,self.length) if self.length > 1 else 0
        self.key = (self.s,self.residue)
        self.period = self.clock(self.length)
        self.visits_per_period = self.count_to_macro(self.length)
        index = self._index_for_head(a)
        self.phase = self.clock(index)

    def _index_for_head(self,a):
        return (((a-2-self.residue)//self.g)*self.inverse) % self.length

    def _hits(self, residue, steps):
        self.work['residue_queries'] += 1
        if (residue-self.residue) % self.g:
            return 0
        first = (((residue-self.residue)//self.g)*self.inverse) % self.length
        return 0 if steps <= first else 1+(steps-first-1)//self.length

    def clock(self, steps):
        if type(steps) is not int or steps < 0:
            raise ValueError('nonnegative integer macro count required')
        self.work['clock_queries'] += 1
        if self.s == 2:
            return 11*steps
        return ((self.s+7)*steps+(self.s+4)*self._hits(self.q-2,steps)
                -4*self._hits(self.q-1,steps))

    def count_to_macro(self, steps):
        if type(steps) is not int or steps < 0:
            raise ValueError('nonnegative integer macro count required')
        if self.s == 2:
            return 2*steps
        result = 3*steps
        if self.s >= 4:
            result += self._hits(self.q-2,steps)-self._hits(self.q-3,steps)
        if self.s >= 5:
            result -= self._hits(self.q-4,steps)
        if self.s <= 4:
            result -= self._hits(self.q-1,steps)
        return result

    def macro_parameters(self,index):
        j = (self.residue+2*index) % self.q
        return j+2,self.s-j-2

    def _find_macro(self,time):
        low, high = 0,self.length
        while low+1 < high:
            middle = (low+high)//2
            self.work['macro_search_steps'] += 1
            if self.clock(middle) <= time:
                low = middle
            else:
                high = middle
        return low,time-self.clock(low)

    def _within(self,index,time,count=False):
        a,b = self.macro_parameters(index)
        z, total = (1,a,1,b),0
        for _ in range(6):
            duration = z[0]+1
            if count:
                total += section_prefix(z,min(time,duration),self.work)
                if time <= duration:
                    return total
            elif time < duration:
                return section_at(z,time,self.work)
            time -= duration
            z,_ = section_return(z,self.work)
        raise AssertionError('macro interval exceeded its six-return bound')

    def state_at(self,time):
        if type(time) is not int:
            raise ValueError('integer time required')
        index,within = self._find_macro(time % self.period)
        return self._within(index,within)

    def _before(self,time):
        laps,remainder = divmod(time,self.period)
        index,within = self._find_macro(remainder)
        return (laps*self.visits_per_period+self.count_to_macro(index)
                +self._within(index,within,count=True))

    def terminal_visits(self,start,duration):
        if type(start) is not int or type(duration) is not int or duration < 0:
            raise ValueError('integer start and nonnegative duration required')
        start %= self.period
        return self._before(start+duration)-self._before(start)

    @classmethod
    def locate(cls,state,work=None):
        x = checked_word(state)
        if len(x) != 5 or x[0] == 0:
            raise ValueError('five-cell positive-head state required')
        work = Counter() if work is None else work
        elapsed = x[0]-1
        z = inject(x[1:],elapsed,work)
        for step in range(7):
            if z[0] == 1 and z[2] == 1 and z[1] >= 2:
                orbit = cls(z[1],z[3],work)
                orbit.phase = (orbit.phase-elapsed) % orbit.period
                return orbit
            if step < 6:
                z,duration = section_return(z,work)
                elapsed += duration
        raise ValueError('state is outside the quadratic five-cell family')


def advance(state,duration,work=None):
    if type(duration) is not int or duration < 0:
        raise ValueError('nonnegative integer duration required')
    orbit = QuadraticFiveOrbit.locate(state,work)
    return dict(endpoint=orbit.state_at(orbit.phase+duration), elapsed=duration,
                terminal_visits=orbit.terminal_visits(orbit.phase,duration),
                period=orbit.period, macro_period=orbit.length)


def orbit_shift(source,target,work=None):
    first = QuadraticFiveOrbit.locate(source,work)
    second = QuadraticFiveOrbit.locate(target,work)
    return ((second.phase-first.phase) % first.period if first.key == second.key else None)

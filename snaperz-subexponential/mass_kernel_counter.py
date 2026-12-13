"""Count even packed laps with maximal lifted intervals in every wall search."""

from dataclasses import dataclass
from functools import cache

from mass_kernel_lift import Segment, present, reserve, transition
from wall_even import Even, Label
from wall_stacks import Count


class Reduced(Even):
    """Powers of QJ, clipped on first reaching a cost below the half mass."""

    def __init__(self):
        super().__init__()
        self.power = cache(self._power)

    def _power(self, m, x, level):
        if not level:
            return transition(self, m, x, induced=True)
        a = self.power(m, x, level-1)
        if self.label(a.end).cost < m:
            return a
        return a.then(self.power(m, a.end, level-1))

    def through(self, m, x, budget):
        """Longest affordable prefix, ending earlier at the first lower cost."""
        level = 0
        while True:
            arc = self.power(m, x, level)
            if arc.debit > budget:
                break
            if self.label(arc.end).cost < m:
                return arc
            level += 1
        result = Segment(x)
        for k in reversed(range(level)):
            arc = self.power(m, result.end, k)
            if result.debit+arc.debit <= budget:
                result = result.then(arc)
                if self.label(arc.end).cost < m:
                    break
        return result


@dataclass
class Work:
    outer: int = 0
    direct: int = 0
    short: int = 0
    lifts: int = 0
    steps_lifted: int = 0


class LiftedEven(Even):
    """Use a separate reduced table at half masses up to cap."""

    def __init__(self, cap):
        if type(cap) is not int or cap < 0:
            raise ValueError("nonnegative half-mass cap required")
        self.cap = cap
        self.labels = {(): Label((), 1, 0)}
        self.inside = cache(self._request)
        self.reduced = Reduced()
        self.work = Work()

    def label(self, x):
        if x not in self.labels:
            row = self._label(x)
            self.labels[x] = row
            self.labels[row.mate] = Label(x, row.cost, row.span)
        return self.labels[x]

    def _request(self, m, name):
        # Paired caching keeps both endpoint prefixes available to callers.
        self.label(name)
        result = self._inside(m, name)
        self.label(result[0])
        return result

    def lifts(self, m, x):
        """All admissible low digits of the fresh name x, in prefix order."""
        e = self.reduced
        for k in range(max(0, len(x)-2*self.cap+2), len(x)):
            w, y = x[k], x[:k]
            label = self.label(y)
            if w >= label.span:
                continue
            j = m-label.cost+1
            if j > self.cap:
                continue
            tail = x[k+1:]
            if not present(e, j, tail) or w+reserve(e, tail) >= label.span:
                continue
            assert e.label(tail).cost == j and e.label(tail).span
            yield k, j

    def jump(self, m, x):
        """Take one maximal lift or return None for an explicit step."""
        pivot = next(self.lifts(m, x), None)
        if pivot is None:
            return None
        k, j = pivot
        arc = self.reduced.through(j, x[k+1:], x[k])
        if not arc.steps:
            return None
        end = x[:k]+(x[k]-arc.debit,)+arc.end
        self.work.lifts += 1
        self.work.steps_lifted += arc.steps
        return Segment(end, arc.steps, arc.ticks, arc.positive)

    def _inside(self, m, name):
        if not name or name[-1]:
            self.work.short += 1
            return super()._inside(m, name)
        # Its parent is below cost m. A lift is tried only at cost m.
        x = name[:-1]
        elapsed = 0
        while True:
            self.work.direct += 1
            y, d = self.inside(m, x)
            if x == y:
                return name, 1+2*elapsed+d
            elapsed += d
            x, c, span = self.label(y)
            if c < m:
                return y+(0,), 1+elapsed
            if y == x:
                return name, 1+2*elapsed+span
            elapsed += span
            part = self.jump(m, x)
            if part is not None:
                x = part.end
                elapsed += part.ticks
                last = self.label(x)
                if last.cost < m:
                    return last.mate+(0,), 1+elapsed-last.length(m)

    def count(self, n):
        if type(n) is not int or n < 2 or n % 2:
            raise ValueError("positive even width required")
        if n == 2:
            return Count(2, 1, 1)
        m = n//2
        origin = x = (0,)*(n-3)
        visits = ticks = 0
        while True:
            # At the origin a positive-time step cannot have zero debit.
            self.work.outer += 1
            self.work.direct += 1
            one = transition(self, m, x, induced=True)
            x = one.end
            visits += one.positive
            ticks += one.ticks
            if x == origin:
                break
            part = self.jump(m, x)
            if part is not None:
                x = part.end
                visits += part.positive
                ticks += part.ticks
                if x == origin:
                    break
        return Count(2*ticks, visits, visits)

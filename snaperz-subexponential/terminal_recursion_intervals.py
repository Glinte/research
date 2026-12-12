"""Maximal admissible suffix intervals in both directions around a head cycle."""

from bisect import bisect_left, bisect_right
from math import comb

from terminal_recursion_family import LiftedReservoir
from terminal_recursion_local import Local
from terminal_recursion_translation import Suffixes


class Cycle:
    """Two monotone arrays indexed by the ordinary suffix head itinerary."""

    def __init__(self, oracle, start):
        self.heads = []
        self.ticks = []
        self.visits = []
        self.right = []
        self.left = []
        self.bad = {}
        elapsed = visits = 0
        state = start
        while True:
            i, b = state
            t, margin = oracle.summary(i+(b,))
            self.heads.append(state)
            self.ticks.append(elapsed)
            self.visits.append(visits)
            self.right.append(elapsed+t)
            self.left.append(elapsed+t-margin)
            for h in range(1, oracle.peak(i, b)+1):
                self.bad.setdefault(h, []).append(len(self.heads)-1)
            elapsed += oracle.cost(i, b)
            visits += oracle.visits(i, b)
            state = oracle.advance(i, b)
            if state == start:
                break
        self.period = elapsed
        self.total = visits

    def jump(self, j, anchor, cap, target=None, backward=False):
        """Longest valid arc from head j, omitting all lists at or above target."""
        size = len(self.heads)
        shift = anchor-self.right[j]
        if backward:
            # Find the first lifted left endpoint with left[j]+shift >= 0.
            a = self.left
            copies, rem = divmod(-shift-a[0]-1, self.period)
            end = copies*size+bisect_left(a, a[0]+rem+1)
        else:
            # Find the last lifted right endpoint with right[j]+shift <= cap.
            a = self.right
            copies, rem = divmod(cap-shift-a[0], self.period)
            end = copies*size+bisect_right(a, a[0]+rem)-1
        if target is not None:
            bad = self.bad.get(max(1, target))
            if bad:
                cut = bisect_left(bad, j)
                if backward:
                    barrier = bad[cut-1] if cut else bad[-1]-size
                    end = max(end, barrier+1)
                else:
                    barrier = bad[cut] if cut < len(bad) else bad[0]+size
                    end = min(end, barrier)
        if end == j:
            return None
        copies, k = divmod(end, size)
        final = self.right[k]+shift+copies*self.period
        elapsed = abs(self.ticks[k]-self.ticks[j]+copies*self.period)
        visits = abs(self.visits[k]-self.visits[j]+copies*self.total)
        return self.heads[k], final, elapsed, visits


class Intervals:
    """Use a lazily materialized ordinary cycle at any admissible suffix."""

    def skip(self, i, head, target=None, backward=False):
        o = self.ordinary
        first = 0 if o.overflow else max(0, len(i)+2-o.cycle_limit)
        for t in range(first, len(i)):
            m = len(i)-t+2
            k = i[t]
            if k < m:
                continue
            p, z = i[:t], i[t+1:]
            if m > o.cycle_limit and self.stays(p) <= comb(2*m, m)//(m+1):
                continue
            info = o.summary(z+(head,))
            if info is None or info[1] >= k:
                continue
            cycle, index = o.cycle(z, head)
            h = self.height(p)
            ceiling = None if target is None else target-h
            step = cycle.jump(index, k-1, self.stays(p), ceiling, backward)
            if step is not None:
                (w, side), anchor, elapsed, visits = step
                if h < len(p)+1:
                    visits = 0
                return (p+(anchor+1,)+w, side), elapsed, visits
        return None


class Arcs(Intervals, Local):
    """Ordinary solver with arithmetic jumps over whole and partial periods."""

    def __init__(self, cycle_limit, limit=None, cache_size=None, *, overflow=False):
        if type(cycle_limit) is not int or cycle_limit < 3:
            raise ValueError("cycle limit at least three required")
        super().__init__(Suffixes(3), limit, cache_size)
        self.cycle_limit = cycle_limit
        self.overflow = overflow
        self.cycles = {}

    def cycle(self, i, head):
        start = i, head
        if start not in self.cycles:
            cycle = Cycle(self, start)
            for j, state in enumerate(cycle.heads):
                self.cycles[state] = cycle, j
        return self.cycles[start]


class IntervalReservoir(Intervals, LiftedReservoir):
    """Use the ordinary solver for partial suffix intervals at a weighted seed."""

    def __init__(self, family, ordinary, cache_size=None):
        if not isinstance(ordinary, Arcs):
            raise ValueError("an ordinary arc solver is required")
        super().__init__(family, ordinary, cache_size)

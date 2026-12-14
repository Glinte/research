"""An exact turn counter with a shared table of shortened time intervals."""

from collections import Counter
from dataclasses import dataclass

from snaperz import sweep
from terminal_atoms import size
from terminal_component import Vertex
from terminal_passage import left_choices, one, pad, remove_left, right_choices
from terminal_section import marker
from terminal_turns import Turn


def origin(n):
    code = (n-2,)+(0,)*(n-3) if n > 2 else ()
    return Vertex(False, Turn((), code))


def row(v):
    return v.turn.state + (1,)*v.lower


def dyads(a, b):
    """The usual maximal aligned binary intervals in [a,b)."""
    while a < b:
        span = 1 << ((b-a).bit_length()-1)
        if a:
            span = min(span, a & -a)
        yield a, span
        a += span


@dataclass(frozen=True)
class Result:
    period: int
    visits: int
    epsilon: int
    pulses: int


class Table:
    _one = staticmethod(one)

    def __init__(self, margin=1, leaf=1, direct=0):
        """Limit each power to at most (current width - margin) cells.

        Parameters leaf and direct are cutoffs for literal work in ticks.
        """
        if any(type(x) is not int for x in (margin, leaf, direct)):
            raise ValueError("integer settings required")
        if margin < 1 or leaf < 1 or direct < 0:
            raise ValueError("positive margin and leaf, nonnegative direct required")
        self.margin, self.leaf, self.direct = margin, leaf, direct
        self.cache = {}
        self.work = Counter()

    def _short(self, x, ticks, watch, observe):
        start = x
        done = 0
        while done < ticks:
            x = sweep(x)
            if observe is not None:
                observe.row(x)
            self.work["sweeps"] += 1
            done += 1
            if watch and x and x[-1]:
                return None
            if x == start:
                ticks = done + (ticks-done) % done
        return x

    def power(self, x, ticks, watch=False, clock=0):
        """Return A^ticks x. When watched, fail at the first positive output."""
        return self._power(x, ticks, watch, clock, None)

    def _power(self, x, ticks, watch, clock, observe):
        self.work["powers"] += 1
        w = len(x)
        if w <= self.margin or ticks <= max(3*w, self.direct):
            return self._short(x, ticks, watch, observe)
        end = clock+ticks
        while True:
            m = marker(x)
            if m is not None:
                v = m.mirror()
                break
            x = sweep(x)
            if observe is not None:
                observe.row(x)
            clock += 1
            self.work["sweeps"] += 1
            if watch and x[-1]:
                return None
        mode = "terminal" if watch else "power"
        for a, span in dyads(clock, end-3*w):
            if a+span <= clock:
                continue
            p, hit = self._block(v, clock, a, span, mode)
            if hit:
                return None
            if observe is not None:
                observe.passage(p)
            clock += p.ticks
            v = p.end
        return self._short(row(v), end-clock, watch, observe)

    @staticmethod
    def _key(v):
        return v

    @staticmethod
    def _rights(v, cap):
        for h, j in right_choices(v, cap):
            yield pad(v, h, j), v.turn.code[j:]

    def _lookup(self, v, need, power, mode):
        v = self._key(v)
        p = self.cache.get((v, need))
        if p is not None:
            self.work["exact"] += 1
            return p
        cap = size(v)-self.margin
        if cap <= 0:
            return None
        rights = [(v, None), *self._rights(v, cap)]
        for q in [0, *left_choices(v, cap)]:
            for candidate, r in rights:
                if not q and r is None:
                    continue
                short = remove_left(candidate, q)
                p = self.cache.get((short, need))
                if p is None or (mode == "terminal" and p.visits):
                    continue
                self.work["trials"] += 1
                lifted = p.lift(v.turn.z[:q], r, power)
                if lifted is None:
                    continue
                self.work["left" if q else "right"] += 1
                if q and r is not None:
                    self.work["both"] += 1
                self.work["lifted_ticks"] += lifted.ticks
                return lifted
        return None

    def _block(self, v, clock, a, span, mode):
        """Through the first mark at or beyond a+span. clock is a mark."""
        end = a+span
        need = end-clock
        assert 0 < need <= span
        while span > 1 and need <= span//2:
            span //= 2
            a = end-span

        def power(x, ticks, watch, observe=None):
            return self._power(x, ticks, watch, clock, observe)

        p = self._lookup(v, need, power, mode)
        if p is not None:
            if mode == "terminal" and p.visits:
                return None, True
            return p, False

        self.work["expanded"] += 1
        if need <= self.leaf:
            until = clock
            while until < end:
                arc = self._one(v)
                self.work["turns"] += 1
                if mode == "terminal" and arc.visits:
                    return None, True
                p = arc if p is None else p.then(arc)
                until += arc.ticks
                v = arc.end
                if mode == "root" and v == self.root:
                    return p, True
        else:
            mid = end-span//2
            p, hit = self._block(v, clock, a, span//2, mode)
            if hit:
                return p, True
            if clock+p.ticks < end:
                second, hit = self._block(p.end, clock+p.ticks, mid, span//2, mode)
                if second is None:
                    return None, True
                p = p.then(second)
                if hit:
                    return p, True
        small, _, _ = p.reduce(self.margin, power)
        self.cache[self._key(small.start), need] = small
        self.work["stored"] += 1
        return p, False

    def packed(self, n):
        """Compute a fresh count. No entry may hide an earlier root visit."""
        if type(n) is not int or n < 1:
            raise ValueError("positive integer width required")
        self.cache.clear()
        self.work.clear()
        if n == 1:
            return Result(1, 1, 0, 1)
        self.root = origin(n)
        p, hit = self._block(self.root, 0, 0, 1 << (2*n), "root")
        if not hit:
            raise AssertionError("exceeded Catalan bound")
        epsilon = p.visits % 2
        return Result(p.ticks, p.visits, epsilon, (1+epsilon)*p.ticks-n+1)

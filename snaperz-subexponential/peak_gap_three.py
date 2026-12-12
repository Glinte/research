"""One more core reduction at every even residual width or d <= 3."""

from math import lcm

from peak_gap_four import _difference, _translate
from peak_gap_four_count import _series
from peak_gap_kernel import EXPONENTS
from peak_gap_observe import Wall
from peak_gap_wide import Segment, Wide, _add


class Three(Wide):
    """First return to two entries below T and one more below H."""

    def __init__(self, s, d, q):
        if s % 2 and d > 3:
            raise ValueError("need even residual width or d <= 3")
        super().__init__(s, d, q)
        self.high = (2*s*s+5)*self.threshold
        self.modulus = lcm(d+1 if d >= 2 else 1, 2*d+q+1 if q >= 3 else 1)
        self.calls = self.skipped = 0

    def first(self, x):
        self.calls += 1
        return super().first(x)

    def deep(self, x):
        return sum(a < self.high for a in x) >= 3 and len(self.small(x)) >= 2

    def mode(self, x):
        if len(self.small(x)) < 2:
            raise ValueError("mode requires a point of the two-coordinate core")
        bounded = tuple((i, a) for i, a in enumerate(x) if a < self.high)
        if len(bounded) >= 3:
            return None
        return bounded, tuple(a % self.modulus for a in x if a >= self.high)

    @staticmethod
    def _repeat(history, x, rows):
        """Detect two identical consecutive translated loop displacements."""
        if history is None:
            return None
        k = len(rows)
        for j in reversed(history):
            i = 2*j-k
            if i < 0:
                break
            if i in history:
                a, b = rows[i][0], rows[j][0]
                if all(v+w == 2*u for v, u, w in zip(a, b, x)):
                    return i, j
        return None

    def _finish(self, x, total, rows, pair):
        i, j = pair
        l = j-i
        start, prefix = rows[i]
        step = _difference(x, rows[j][0])
        if not any(step):
            raise AssertionError("closed orbits should already have returned")
        limit = 1+min((v-self.high)//(v-u)
                      for k in range(i, j)
                      for v, u in zip(rows[k][0], rows[k+l][0]) if u < v)
        if limit < 2:
            raise AssertionError("unverified translated loop")
        first = _difference(rows[j][1], prefix)
        second = _difference(total, rows[j][1])
        total = _add(prefix, _series(first, second, limit))
        x = _translate(start, step, limit)
        self.skipped += (limit-2)*l
        for _ in range(l):
            if self.deep(x):
                return Segment(x, total)
            r = self.first(x)
            x, total = r.target, _add(total, r.weights)
        raise AssertionError("failed to cross a predicted guard")

    def toward(self, x):
        """From a two-coordinate core point, find the next deeper visit.

        If the cycle never visits the deeper core, return its primitive
        duration instead. A starting deep point is a time-zero hit.
        """
        start = x
        rows = []
        seen = {}
        direct = {}
        total = (0,)*5
        while (key := self.mode(x)) is not None:
            if rows and x == start:
                return Segment(x, total, True)
            pair = (self._repeat(direct.get(key[0]), x, rows)
                    or self._repeat(seen.get(key), x, rows))
            if pair is not None:
                return self._finish(x, total, rows, pair)
            direct.setdefault(key[0], {})[len(rows)] = True
            seen.setdefault(key, {})[len(rows)] = True
            rows.append((x, total))
            r = self.first(x)
            if r.weights[1] > 1:
                direct.clear()
            x, total = r.target, _add(total, r.weights)
        return Segment(x, total)

    def first_three(self, x):
        if not self.deep(x):
            raise ValueError("expected two entries below T and one more below H")
        r = self.first(x)
        t = self.toward(r.target)
        if t.closed:
            raise AssertionError("entered a closed cycle")
        return Segment(t.target, _add(r.weights, t.weights))


def three_wall(kernel, width, mass):
    """Root lap counted using first returns to the deeper core."""
    if kernel not in EXPONENTS or width < kernel+4 or mass < width:
        raise ValueError("expected a known kernel and residual width >=4")
    f = Three(width-kernel, 2*kernel-1, EXPONENTS[kernel])
    x = root = f.encode((mass-kernel,)+(0,)*(f.s-1))
    total = (0,)*5
    queries = 0
    while True:
        r = f.first_three(x)
        x, total = r.target, _add(total, r.weights)
        queries += 1
        if x == root:
            break
    period, returns, top, one, mark = total
    beta = mass-width+1
    o = (period-beta)//2 if mark == beta else None
    t = (o+mass-1) % period if o is not None else None
    return Wall(period, top, one, mark, o, t), returns, queries

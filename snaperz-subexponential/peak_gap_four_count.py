"""Binary-mass ordinary period and full-gap count on widths 8, 12 and 20."""

from dataclasses import dataclass

from peak_gap_four import Four, _difference, _translate
from peak_gap_kernel import EXPONENTS


@dataclass(frozen=True)
class Count:
    period: int
    returns: int
    full_gap_mass: int
    present: bool
    core_calls: int
    skipped_core: int
    corners: int


def _add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def _series(first, second, n):
    return tuple(n*a+n*(n-1)//2*(b-a) for a, b in zip(first, second))


class Counter(Four):
    """Accelerate repeated residue classes with exactly two large entries."""

    zero = (0, 0, 0)

    def __init__(self, d, q):
        super().__init__(d, q)
        self.large = 17*self.n
        self.reset()

    def reset(self):
        self.core_calls = self.skipped_core = self.corners = 0

    def key(self, x):
        """Return None exactly at a corner, within the core."""
        free = [i for i in range(4) if x[i] >= self.large]
        if len(free) < 2:
            return None
        i, j = free
        u, v = [k for k in range(4) if k not in free]
        return i, j, x[u], x[v], x[i] % self.modulus

    def advance(self, x):
        self.core_calls += 1
        passage = self.first_core(x)
        mark = x[3]-self.offset[3] if x[1] == x[2] == 0 else 0
        return passage.target, (passage.clock, passage.returns, mark)

    def passage(self, x):
        """First positive return from a corner to the corner set."""
        if self.key(x) is not None:
            raise ValueError("the passage must start in a corner")
        self.corners += 1
        x, total = self.advance(x)
        seen = {}
        direct = {}
        rows = []
        while (key := self.key(x)) is not None:
            # Between consecutive direct returns no residue is needed.
            if key[:-1] in direct:
                index, strict = direct[key[:-1]], False
                break
            if key in seen:
                index, strict = seen[key], True
                break
            seen[key] = direct[key[:-1]] = len(rows)
            rows.append((x, total))
            x, cost = self.advance(x)
            total = _add(total, cost)
            if cost[1] > 1:
                direct.clear()
        else:
            return x, total

        # Replay one loop. A reversal of the two free labels would
        # return exactly to the first occurrence if this replay succeeds.
        loop = rows[index:]
        start, prefix = loop[0]
        first = _difference(total, prefix)
        second = self.zero
        step = _difference(x, start)
        limit = None
        for y, _ in loop:
            if self.key(x) is None:
                return x, _add(total, second)
            size = 5 if strict else 4
            if self.key(x)[:size] != self.key(y)[:size]:
                raise AssertionError("two-large-coordinate mode changed")
            for a, b in zip(y, x):
                if a > b:
                    r = 1+(a-self.large)//(a-b)
                    limit = r if limit is None else min(limit, r)
            x, cost = self.advance(x)
            second = _add(second, cost)
        if limit is None or limit < 2 or x != _translate(start, step, 2):
            raise AssertionError("a complete replay must have nonzero translation")

        # A whole loop only needs the source rows in the two-large regime.
        # The last target may itself be the first corner.
        x = _translate(start, step, limit)
        total = _add(prefix, _series(first, second, limit))
        self.skipped_core += (limit-2)*len(loop)
        for _ in loop:
            if self.key(x) is None:
                return x, total
            x, cost = self.advance(x)
            total = _add(total, cost)
        raise AssertionError("first failing guard did not reach a corner")

    def totals(self, mass):
        """Accumulate the weight vector over a reduced root lap."""
        self.reset()
        x = root = self.encode((mass, 0, 0, 0))
        total = self.zero
        while True:
            x, cost = self.passage(x)
            total = _add(total, cost)
            if x == root:
                return total

    def count(self, mass):
        """Count a reduced root lap at residual mass M."""
        period, returns, mass_sum = self.totals(mass)[:3]
        return Count(period, returns, mass_sum, mass_sum == mass-3,
                     self.core_calls, self.skipped_core, self.corners)


def count(width, mass):
    """Count ordinary sweeps from the root (mass, 0, ..., 0)."""
    if width not in (8, 12, 20) or type(mass) is not int or mass < width:
        raise ValueError("expected width 8, 12 or 20 and mass >= width")
    k = width-4
    return Counter(2*k-1, EXPONENTS[k]).count(mass-k)

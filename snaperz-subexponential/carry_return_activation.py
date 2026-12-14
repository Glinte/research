"""Measure isolated site activations and their exact rank endpoint subset."""

from typing import NamedTuple

from rank_cover import step
from rank_merge import Merge, Run
from snaperz import sweep


class Endpoint(NamedTuple):
    left: int
    right: int
    core: bool


def endpoints(last, row, tick):
    """Update latest positive times, emit half-open ranges of mass at least two.

    The stack holds blocks in increasing order of latest-time minima.
    Two old minima per block track the entire block and the block
    excluding its final site. A vacant exterior is a strict lower level.
    """
    stack = []
    mass = [0]
    for i, x in enumerate(row + (0,)):
        if i < len(row):
            old = last[i]
            if x:
                last[i] = tick
            now = last[i]
        else:
            old = now = 0

        start = i
        minimum = interior = tick + 1
        while stack and stack[-1][0] > now:
            level, a, prev, inside = stack.pop()
            interior = inside if start == i else min(prev, interior)
            minimum = min(prev, minimum)
            start = a
            if minimum < level and mass[i] - mass[a] >= 2:
                yield Endpoint(a, i, level == tick or interior < level)

        if now:
            if stack and stack[-1][0] == now:
                _, start, prev, _ = stack.pop()
                minimum = min(prev, minimum)
            stack.append((now, start, min(minimum, old), minimum))
        mass.append(mass[-1] + x)


def measure(n, cap=None):
    """Distinct site words, distinct trimmed core words and ticks scanned."""
    if n < 1:
        raise ValueError("positive width required")
    x = (n,) + (0,) * (n - 1)
    last = [0] * n
    sites, core = set(), set()
    t = 0
    while cap is None or t < cap:
        x = sweep(x)
        t += 1
        for a, b, keep in endpoints(last, x, t):
            sites.add(x[a:b])
            if keep:
                while not x[b - 1]:
                    b -= 1
                core.add(x[a:b])
        if x[0] == n:
            break
    return sites, core, t


def later(earlier, offset, updates):
    return tuple(a if not b else offset + b for a, b in zip(earlier, updates))


class TimedRun(NamedTuple):
    ticks: int
    end: tuple
    peak: int
    parity: int
    last: tuple

    def fits(self, ticks, target):
        assert target is None
        return self.ticks <= ticks

    def then(self, other):
        run = Run(*self[:4]).then(other)
        if isinstance(other, TimedRun):
            return TimedRun(*run, later(self.last, self.ticks, other.last))
        return run


class TimedMerge(Merge):
    """Add latest activations to full powers and every committed merge frame."""

    def __init__(self):
        super().__init__()
        self.times = {}

    def activations(self, x, ticks):
        """Latest positive output per site. The entire interval is certified."""
        if not ticks:
            return (0,) * len(x)
        if len(x) == 1:
            return (ticks,)
        before = self._known(x, ticks, None)
        if before is not None:
            if before.ticks == ticks:
                return before.last
            x, ticks = before.end, ticks - before.ticks
        prefix, parts = next(f for f in reversed(self._frames(x)) if f.prefix.ticks <= ticks)
        last = list(self.times[x, prefix.ticks]) if prefix.ticks else [0] * len(x)
        if prefix.ticks != ticks:
            for part in parts:
                # The child may begin before this frame. Take maxima on the overlap.
                start = part.birth.ticks
                for i, t in enumerate(self.activations(part.row, ticks - start), part.site):
                    if t:
                        last[i] = max(last[i], start + t)
        return tuple(last) if before is None else later(before.last, before.ticks, last)

    def _merge(self, event):
        x, t = event.row, event.local
        last = list(self.activations(x, t - 1))
        super()._merge(event)
        run = self.frames[x][-1].prefix
        for site in run.end:
            last[site] = t
        self.times[x, t] = tuple(last)
        if x in self.cache:
            self.cache[x][0] = TimedRun(*run, tuple(last))

    def advance(self, x, ticks):
        """Exact power on a normalized row in a known free interval."""
        while (event := self._pending(x, ticks)) is not None:
            self._merge(event)
        return TimedRun(*self._read(x, ticks)[:4], self.activations(x, ticks))

    def before_terminal(self, x):
        """Stop just before the first positive terminal, even on a merge tie."""
        target, bound = len(x) - 1, 4 ** len(x)
        assert target and x[-1] < target
        limit = 1
        while True:
            event = self._pending(x, limit)
            ready = event.ticks - 1 if event else limit
            run = self._read(x, ready)
            if run.peak >= target:
                lo, hi = 0, ready
                while hi - lo > 1:
                    mid = (lo + hi) // 2
                    if self._read(x, mid).peak >= target:
                        hi = mid
                    else:
                        lo = mid
                return self.advance(x, lo)
            if event is not None:
                self.work.sweeps += 1
                if step(run.end)[-1] == target:
                    return TimedRun(*run[:4], self.activations(x, ready))
                self._merge(event)
            else:
                if limit == bound:
                    raise ValueError("the terminal site never activates")
                limit = min(bound, 2 * limit)


def positions(row):
    return tuple(i for i, x in enumerate(row) for _ in range(x))


def piles(p):
    x = [0] * len(p)
    for i in p:
        x[i] += 1
    return tuple(x)


class Jump(NamedTuple):
    width: int
    ticks: int
    row: tuple
    latest: tuple
    parity: int


def jump(table, x, last, now):
    """Use one active terminal query and one power. 'last' is in absolute time."""
    q = last.index(min(last)) + 1
    n = len(x)
    if q == 1:
        assert x == (1,) * n
        y = sweep(x)
        h, parity = 0, 1
    else:
        left = table.before_terminal(positions(x[:q]))
        h = left.ticks
        if q < n:
            right = table.advance(positions(x[q:]), h)
            parity = ((right.parity >> (n - q - 1)) & 1) ^ (right.end[-1] == n - q - 1)
            latest = left.last + right.last
            z = piles(right.end)
        else:
            parity, z, latest = 0, (), left.last
        last = later(last, now, latest)
        y = sweep(piles(left.end) + z)
    newest = tuple(now + h + 1 if v else old for v, old in zip(y, last))
    return Jump(q, h + 1, y, newest, parity)


class Oldest(TimedMerge):
    """Follow changes of the first block in the sorted activation factorization."""

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.jumps = []
        start = x = (1,) * n
        last = (0,) * n
        elapsed = parity = 0
        while True:
            part = jump(self, x, last, elapsed)
            self.jumps.append(part)
            x, last = part.row, part.latest
            elapsed += part.ticks
            parity ^= part.parity
            if x == start:
                epsilon = parity if n > 1 else 0
                return dict(period=elapsed, epsilon=epsilon, pulses=(1 + epsilon) * elapsed - n + 1)

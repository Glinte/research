"""Count packed laps by recursively covering bands of adjacent particle cuts."""

from dataclasses import dataclass
from typing import NamedTuple


ROOT = -1


def step(x):
    """Ordinary rank sweep. The first particle in an isolated slice is fixed."""
    y = list(x)
    for i in range(1, len(x)):
        gap = x[i] - y[i-1]
        if gap == 1:
            y[i] -= 1
        elif gap == 0 and (i+1 == len(x) or x[i+1] > x[i]):
            y[i] += 1
    return tuple(y)


def contacts(x):
    """Bit i is set when the output gap across cut i is at most one."""
    return sum(1 << i for i in range(1, len(x)) if x[i]-x[i-1] < 2)


def band(width, margin):
    """Choose cuts leaving at least margin particles on each side."""
    if width < 2*margin:
        return 0
    return (1 << (width-margin+1)) - (1 << margin)


def finished(x, target):
    if target is None:
        return False
    return x[-1] == 0 if target == ROOT else x[-1] >= target


class Span(NamedTuple):
    ticks: int
    before: tuple
    end: tuple
    seen: int
    peak: int
    root: bool
    parity: int

    def fits(self, ticks, target):
        """The horizon and event may clip the last tick, never the interior."""
        if self.ticks > ticks:
            return False
        if target is None:
            return True
        return not self.root if target == ROOT else self.peak < target

    def then(self, other):
        return Span(self.ticks+other.ticks, other.before, other.end,
                    self.seen | contacts(self.end) | other.seen,
                    max(self.peak, self.end[-1], other.peak),
                    self.root or self.end[-1] == 0 or other.root,
                    self.parity ^ other.parity)


@dataclass
class Work:
    requests: int = 0
    races: int = 0
    retries: int = 0
    sweeps: int = 0
    shortcuts: int = 0
    units: int = 0


class CoverPowers:
    """Binary powers of the completed covers already present in self.cache."""

    def _power(self, x, level):
        """Combine already available covers. Never request a missing cover."""
        stack = [(x, level)]
        while stack:
            y, k = stack[-1]
            row = self.cache.get(y)
            if row is None:
                return None
            if k < len(row):
                stack.pop()
                continue
            prior = row[-1]
            other = self.cache.get(prior.end)
            if other is None:
                return None
            if len(other) < len(row):
                stack.append((prior.end, len(row)-1))
            else:
                row.append(prior.then(other[len(row)-1]))
        return self.cache[x][level]

    def _known(self, x, ticks, target):
        """Maximal safe sequence of currently known covers in one trial."""
        if x not in self.cache:
            return None
        level = 0
        part = None
        while (1 << level) <= ticks:
            trial = self._power(x, level)
            if trial is None or not trial.fits(ticks, target):
                break
            part = trial
            level += 1
        for k in range(level-2, -1, -1):
            if part.ticks == ticks or finished(part.end, target):
                break
            trial = self._power(part.end, k)
            if trial is not None and trial.fits(ticks-part.ticks, target):
                part = part.then(trial)
        return part


class Cover(CoverPowers):
    """Cache full covers and their binary powers. Clip earlier events exactly."""

    def __init__(self, margin=2):
        if type(margin) is not int or margin < 1:
            raise ValueError("positive margin required")
        self.margin = margin
        self.cache = {}
        self.work = Work()

    def _single(self, x):
        self.work.sweeps += 1
        return Span(1, x, step(x), 0, -1, False, 1 << x[-1])

    def _request(self, x, ticks, target):
        self.work.requests += 1
        out = None
        while True:
            yield
            known = self._known(x, ticks, target)
            if known is not None:
                self.work.shortcuts += 1
                out = known if out is None else out.then(known)
                x = known.end
                ticks -= known.ticks
                if not ticks or finished(x, target):
                    return out
            # Nothing else can be replayed before the next missing or clipped
            # cover. Enter it before yielding control to a competing trial.
            part = yield from self._cover(x, ticks, target)
            out = part if out is None else out.then(part)
            x = part.end
            ticks -= part.ticks
            if not ticks or finished(x, target):
                return out

    def _cover(self, x, ticks, target):
        """Advance until all cuts were seen, unless the query ends earlier."""
        start = x
        missing = band(len(x), self.margin)
        out = None
        while True:
            yield
            one = self._single(x)
            free = missing & ~contacts(one.end)
            if not free or ticks == 1 or finished(one.end, target):
                part = one
            else:
                # The chosen cut stays free until the first lower contact.
                j = (free & -free).bit_length()-1
                part = yield from self._split(x, j, ticks, target)
            missing &= ~(part.seen | contacts(part.end))
            out = part if out is None else out.then(part)
            if not missing:
                self.cache.setdefault(start, [out])
                return out
            x = part.end
            ticks -= part.ticks
            if not ticks or finished(x, target):
                return out

    def _split(self, x, j, ticks, target):
        """Combine independent sweeps up to one tick before the first event."""
        q = x[j]
        left, right = x[:j], tuple(v-q for v in x[j:])
        # An isolated right side cannot reach a root across the free gap.
        watch = None if target in (None, ROOT) else target-q
        if watch is not None:
            # Each right move ends one site past the preceding particle.
            high = max(v+len(right)-i-1 for i, v in enumerate(right))
            if watch > high:
                watch = None
        if watch is None:
            a = yield from self._request(left, ticks, q-1)
            b = yield from self._request(right, a.ticks, None)
        else:
            assert watch > 0
            a, b = yield from self._race((left, q-1), (right, watch), ticks)
        assert a.ticks == b.ticks
        before = a.before + tuple(q+v for v in b.before)
        self.work.sweeps += 1
        return Span(a.ticks, before, step(before), a.seen | (b.seen << j),
                    b.peak + q if b.peak >= 0 else -1, False, b.parity << q)

    def _race(self, left, right, ticks):
        """A longer interval can cost less to discover. Interleave both trials."""
        self.work.races += 1
        inputs = (left, right)
        trials = [self._request(x, ticks, h) for x, h in inputs]
        i = 0
        while True:
            try:
                next(trials[i])
            except StopIteration as done:
                a = done.value
                break
            yield
            i = 1-i
        other, h = inputs[1-i]
        b = yield from self._request(other, a.ticks, h)
        if b.ticks < a.ticks:
            # The other original query had the earlier event. It can finish
            # within the real trajectory too, including its initial trial.
            self.work.retries += 1
            original = yield from trials[1-i]
            assert original.ticks == b.ticks
            first, h = inputs[i]
            a = yield from self._request(first, b.ticks, h)
        return (a, b) if i == 0 else (b, a)

    def query(self, x, ticks, target=None):
        """Last particle's first post-step hit >= target, or the capped endpoint.

        x lists nondecreasing particle sites from zero. ROOT asks to return
        to the all-zero row. The parity mask counts pre-step last positions.
        """
        x = tuple(x)
        if (not x or x[0] != 0 or any(type(v) is not int for v in x)
                or any(a > b for a, b in zip(x, x[1:]))):
            raise ValueError("ordered particle sites starting at zero required")
        if type(ticks) is not int or ticks < 1:
            raise ValueError("positive horizon required")
        if target is not None and (type(target) is not int or target < ROOT):
            raise ValueError("invalid target")
        run = self._request(x, ticks, target)
        while True:
            try:
                next(run)
                self.work.units += 1
            except StopIteration as done:
                return done.value

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        full = self.query((0,)*n, 4**n, ROOT)
        assert not full.end[-1]
        epsilon = (full.parity >> (n-1)) & 1 if n > 1 else 0
        return dict(period=full.ticks, epsilon=epsilon,
                    pulses=(1+epsilon)*full.ticks-n+1)

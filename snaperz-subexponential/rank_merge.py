"""Build greedy rank covers in the order of the first unprocessed merges."""

from dataclasses import dataclass
from typing import NamedTuple

from rank_cover import CoverPowers, step


class Run(NamedTuple):
    """Peak over outputs, parity mask over inputs, including the initial row."""
    ticks: int
    end: tuple
    peak: int = -1
    parity: int = 0

    def then(self, other):
        return Run(self.ticks + other.ticks, other.end, max(self.peak, other.peak),
                   self.parity ^ other.parity)

    def fits(self, ticks, target):
        assert target is None
        return self.ticks <= ticks


class Part(NamedTuple):
    """A component's first rank, base site and normalized row when formed."""
    start: int
    site: int
    row: tuple
    birth: Run


class Frame(NamedTuple):
    prefix: Run
    parts: tuple


class Event(NamedTuple):
    """Time from the caller, row to extend and time relative to that row."""
    ticks: int
    row: tuple
    local: int

    def shift(self, offset):
        return Event(self.ticks + offset, self.row, self.local)


@dataclass
class Work:
    merges: int = 0
    forecasts: int = 0
    reads: int = 0
    sweeps: int = 0
    ties: int = 0


class Merge(CoverPowers):
    """A lazy table of trajectories. A key is the start of one full cover."""

    def __init__(self):
        self.cache = {}
        self.frames = {}
        self.work = Work()

    def _frames(self, x):
        if x not in self.frames:
            initial = Run(0, x)
            parts = tuple(Part(i, v, (0,), initial) for i, v in enumerate(x))
            self.frames[x] = [Frame(initial, parts)]
        return self.frames[x]

    def _read(self, x, ticks):
        """Read a certified prefix without creating any merge events."""
        self.work.reads += 1
        if not ticks:
            return Run(0, x)
        if len(x) == 1:
            return Run(ticks, x, 0, ticks % 2)
        before = self._known(x, ticks, None)
        if before is not None:
            if before.ticks == ticks:
                return before
            x = before.end
            ticks -= before.ticks
        frame = next(f for f in reversed(self._frames(x)) if f.prefix.ticks <= ticks)
        if frame.prefix.ticks == ticks:
            answer = frame.prefix
        else:
            row = []
            for part in frame.parts:
                child = self._read(part.row, ticks - part.birth.ticks)
                row.extend(v + part.site for v in child.end)
            # Only the rightmost component controls terminal observations.
            answer = Run(ticks, tuple(row), max(part.birth.peak, child.peak + part.site),
                         part.birth.parity ^ (child.parity << part.site))
        return before.then(answer) if before is not None else answer

    def _hit(self, part, goal, lower, upper):
        """First hit after lower, or upper+1. The cut is free through lower."""
        target = goal - part.site
        if upper <= lower or self._read(part.row, upper - part.birth.ticks).peak < target:
            return upper + 1
        while upper - lower > 1:
            mid = (lower + upper) // 2
            if self._read(part.row, mid - part.birth.ticks).peak < target:
                lower = mid
            else:
                upper = mid
        return upper

    def _pending(self, x, ticks):
        """Find the earliest event needed by this query. The outer merge wins ties."""
        self.work.forecasts += 1
        if len(x) == 1 or ticks <= 0:
            return None
        known = self._known(x, ticks, None)
        offset = 0
        if known is not None:
            x, offset = known.end, known.ticks
            ticks -= offset
        if not ticks or x in self.cache:
            # A completed cover may have been clipped at the final horizon.
            return None
        prefix, parts = self._frames(x)[-1]
        last = prefix.ticks
        if ticks < last:
            return None

        # Until the first pending child event all component programs are
        # certified, subject to the intervening cuts staying free.
        limit = ticks
        pending = None
        for part in parts:
            trial = self._pending(part.row, limit - part.birth.ticks)
            if trial is not None:
                pending = trial.shift(part.birth.ticks)
                limit = pending.ticks - 1
        if pending is not None and pending.ticks <= last:
            # A disjoint internal event still due on the last recorded tick.
            assert pending.ticks == last
            return pending.shift(offset)

        # Each component sees a fixed right neighbor. Only its last rank
        # can make their first contact, independently of the right motion.
        first = limit + 1
        for left, right in zip(parts, parts[1:]):
            first = self._hit(left, right.site - 1, last, first - 1)
            if first == last + 1:
                break
        if first <= limit:
            return Event(offset + first, x, first)
        if pending is None:
            return None

        # Only the input to the disputed tick is needed to settle a tie.
        before = self._read(x, limit).end
        after = step(before)
        self.work.sweeps += 1
        if any(after[p.start] - after[p.start-1] <= 1 for p in parts[1:]):
            self.work.ties += 1
            return Event(offset + pending.ticks, x, pending.ticks)
        return pending.shift(offset)

    def _merge(self, event):
        """Commit a single event and every simultaneous join on that row."""
        self.work.merges += 1
        x, t = event.row, event.local
        history = self._frames(x)
        previous, parts = history[-1]
        assert previous.ticks < t
        before = self._read(x, t-1)
        after = step(before.end)
        self.work.sweeps += 1
        prefix = Run(t, after, max(before.peak, after[-1]),
                     before.parity ^ (1 << before.end[-1]))
        joined = []
        a = 0
        for k in range(1, len(parts)+1):
            stop = len(x) if k == len(parts) else parts[k].start
            if stop < len(x) and after[stop] - after[stop-1] <= 1:
                continue
            if k == a+1:
                joined.append(parts[a])
            else:
                i = parts[a].start
                base = after[i]
                row = tuple(v-base for v in after[i:stop])
                joined.append(Part(i, base, row, prefix))
            a = k
        assert len(joined) < len(parts)
        history.append(Frame(prefix, tuple(joined)))
        if len(joined) == 1:
            self.cache[x] = [prefix]

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        if n == 1:
            return dict(period=1, epsilon=0, pulses=1)
        root = x = (0,) * n
        elapsed = parity = 0
        bound = 4**n
        while True:
            horizon = 1
            while x not in self.cache:
                event = self._pending(x, horizon)
                if event is None:
                    assert horizon < bound - elapsed
                    horizon = min(2*horizon, bound - elapsed)
                else:
                    self._merge(event)
            link = self.cache[x][0]
            elapsed += link.ticks
            parity ^= link.parity
            x = link.end
            if x == root:
                epsilon = (parity >> (n-1)) & 1
                return dict(period=elapsed, epsilon=epsilon,
                            pulses=(1+epsilon)*elapsed-n+1)

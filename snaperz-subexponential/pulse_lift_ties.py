"""First hits, powers and descending jumps by the first cover of output ties."""

from typing import NamedTuple

from pulse_lift_extension import sweep
from pulse_lift_jumps import blocks
from rank_merge import Event, Frame, Merge, Part, Run


class Edge(NamedTuple):
    endpoint: tuple
    steps: int
    input_parity: int


class Ties(Merge):
    """Fixed positive threshold. Frames record all joins and external rises."""

    def __init__(self, threshold):
        if type(threshold) is not int or threshold < 1:
            raise ValueError("positive threshold required")
        super().__init__()
        self.k = threshold

    def _step(self, x):
        self.work.sweeps += 1
        return sweep(x, (self.k,)*(len(x)-1))

    def _pending(self, x, ticks):
        self.work.forecasts += 1
        if len(x) == 1 or ticks <= 0:
            return None
        known = self._known(x, ticks, None)
        offset = 0
        if known is not None:
            x, offset = known.end, known.ticks
            ticks -= offset
        if not ticks or x in self.cache:
            return None
        prefix, parts = self._frames(x)[-1]
        last = prefix.ticks
        if ticks < last:
            return None

        # A tie in the event clocks goes to the parent. Its decision
        # only needs the input to that step, always certified.
        limit, pending = ticks, None
        for part in parts:
            trial = self._pending(part.row, limit-part.birth.ticks)
            if trial is not None:
                pending = trial.shift(part.birth.ticks)
                limit = pending.ticks-1
        if pending is not None and pending.ticks <= last:
            assert pending.ticks == last
            return pending.shift(offset)

        first = (pending.ticks if pending else ticks)+1
        for left, right in zip(parts, parts[1:]):
            if first <= last+1:
                break
            target = right.site-self.k
            if prefix.end[right.start-1] >= target:
                first = last+1
                break
            first = self._hit(left, target, last, first-2)+1
        if first <= ticks and (pending is None or first <= pending.ticks):
            if pending is not None and first == pending.ticks:
                self.work.ties += 1
            return Event(offset+first, x, first)
        return pending.shift(offset) if pending else None

    def _merge(self, event):
        self.work.merges += 1
        x, t = event.row, event.local
        history = self._frames(x)
        previous, parts = history[-1]
        assert previous.ticks < t
        before = self._read(x, t-1)
        after = self._step(before.end)
        prefix = Run(t, after, max(before.peak, after[-1]),
                     before.parity ^ (1 << before.end[-1]))
        rise = any(after[p.start] > before.end[p.start] for p in parts[1:])
        # A rise at a surviving cut changes the right component's head
        # and the left component's target. Restart all ages on those ticks.
        joined = []
        a = 0
        for b in range(1, len(parts)+1):
            stop = len(x) if b == len(parts) else parts[b].start
            if stop < len(x) and after[stop] == after[stop-1]:
                continue
            if b == a+1 and not rise:
                joined.append(parts[a])
            else:
                i = parts[a].start
                site = after[i]
                row = tuple(v-site for v in after[i:stop])
                joined.append(Part(i, site, row, prefix))
            a = b
        assert rise or len(joined) < len(parts)
        history.append(Frame(prefix, tuple(joined)))
        if len(joined) == 1:
            self.cache[x] = [prefix]

    def query(self, x, ticks, target=None):
        """Stop at a horizon or the first last position >= target, including t=0.

        Input x is an admissible position row. The parity mask is on
        inputs and the maximum is on outputs, as for rank_merge.Run.
        """
        if target is not None and x[-1] >= target:
            return Run(0, x)
        while True:
            event = self._pending(x, ticks)
            limit = event.ticks-1 if event else ticks
            part = self._read(x, limit)
            if target is not None and part.peak >= target:
                low, high = 0, limit
                while high-low > 1:
                    mid = (low+high)//2
                    if self._read(x, mid).peak < target:
                        low = mid
                    else:
                        high = mid
                return self._read(x, high)
            if event is None:
                return part
            self._merge(event)

    def _wait(self, x, j):
        goal = self.k*(len(x)-1)
        k = (self.k,)*(len(x)-1)
        target = x[j]-self.k
        hit = self.query(x[:j], 1 << ((self.k+1)*j), target)
        if hit.end[-1] != target:
            raise ValueError("permanent barrier")
        result = list(hit.end)
        for site, part, _ in blocks(x[j:], k[j:]):
            run = self.query(part, hit.ticks)
            result.extend(v+site for v in run.end)
        bit = (run.parity >> (goal-site)) & 1
        return tuple(result), hit.ticks, bit

    def jump(self, x):
        """The threshold-two descending jump. Only terminal parity is retained."""
        if self.k != 2:
            raise ValueError("threshold two required")
        ticks = parity = 0
        goal = 2*(len(x)-1)
        while True:
            parity ^= x[-1] == goal
            x = self._step(x)
            ticks += 1
            if x[-1] < ticks:
                break
        j = len(x)-1
        while x[j]:
            if x[j]-x[j-1] > 2:
                x, wait, bit = self._wait(x, j)
                ticks += wait
                parity ^= bit
            parity ^= x[-1] == goal
            x = self._step(x)
            ticks += 1
            j -= 1
        return Edge(x, ticks, parity)

    def packed(self, m):
        """Count a packed F lap directly, returning period and terminal parity."""
        if type(m) is not int or m < 1:
            raise ValueError("positive rank count required")
        if m == 1:
            return 1, 1
        root = x = (0,)*m
        t = parity = 0
        cap = 1 << ((self.k+1)*m)
        while True:
            while x not in self.cache:
                event = self._pending(x, cap)
                if event is None:
                    raise ValueError("a cut is never tied")
                self._merge(event)
            link = self.cache[x][0]
            t += link.ticks
            parity ^= link.parity
            x = link.end
            if x == root:
                return t, (parity >> (self.k*(m-1))) & 1


def count(n, table=None):
    """Physical counts by descending jumps with cached prefix hits and powers."""
    if type(n) is not int or n < 2 or n % 2:
        raise ValueError("positive even width required")
    if table is None:
        table = Ties(2)
    x = (0,)*(n//2)
    period = erasure = epsilon = 0
    while True:
        edge = table.jump(x)
        period += 2*edge.steps
        if not erasure:
            erasure = period
        epsilon ^= edge.input_parity
        x = edge.endpoint
        if not x[-1]:
            return dict(period=period, erasure=erasure, excess=period-erasure,
                        epsilon=epsilon, pulses=(1+epsilon)*period-n+1)

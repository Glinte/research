"""Count using separate lists of inverse events and discharge timings.

A site is omitted when both neighbors and the site itself are positive.
The two tapes do not have a common time index. See idle-history.md.
"""

from functools import cache
from typing import NamedTuple

from local_history import Predictor, Work, inverse
from local_history_words import Words


class Event(NamedTuple):
    x: int
    y: int
    right: int
    gap: int


class Timing(NamedTuple):
    left: int
    gains: int
    duration: int


class Tail(NamedTuple):
    x: int
    gains: int = 0
    idle: int = 0


def step(tails):
    """Emit the records at one inverse tick, using the unfinished runs."""
    n = len(tails)
    row = tuple(t.x for t in tails)
    out = inverse(row)
    next_tails, records = [], {}
    for i, (x, gains, idle) in enumerate(tails):
        left = int(i > 0 and row[i-1] > 0)
        right = int(i+1 < n and row[i+1] > 0)
        if left and x and right:
            next_tails.append(Tail(x, gains, idle+1))
            continue
        gap = int(bool(x and not right and gains+idle))
        records[i, 0] = Event(x, out[i], right, gap)
        if x and not right:
            records[i, 1] = Timing(left, gains, idle+1)
        next_tails.append(Tail(out[i], gains+1 if x and right else 0))
    return tuple(next_tails), records


class _Wrong(Exception):
    pass


def _check(test):
    if not test:
        raise _Wrong


class _Site(NamedTuple):
    x: int
    gains: int
    drop: int
    roots: int = 0
    parity: int = 0
    sent: int = 0
    received: int = 0
    need: int = 0


class _Clock(NamedTuple):
    extra: int = 0
    labels: int = 0
    gaps: int = 0
    delays: int = 0


class Frame(NamedTuple):
    tails: tuple
    counts: dict
    parity: int


class Verify:
    """Compare the event times across each edge without merging the two tapes."""

    def __init__(self, words, n):
        self.w = w = words
        self.n = n

        @cache
        def count(a):
            if not a:
                return 0
            if w.children[a]:
                return sum(count(b) for b in w.children[a])
            e = w.value[a]
            return int(e.x > 0 and not e.right)

        @cache
        def extra(b):
            if not b:
                return 0
            if w.children[b]:
                return sum(extra(c) for c in w.children[b])
            return max(0, w.value[b][2]-1)

        @cache
        def site(i, a, old, gains, drop):
            if not a:
                return _Site(old, gains, drop)
            if w.children[a]:
                l, r = w.children[a]
                p = site(i, l, old, gains, drop)
                q = site(i, r, p.x, p.gains, p.drop)
                return _Site(q.x, q.gains, q.drop, p.roots+q.roots, p.parity ^ q.parity,
                             w.join(p.sent, q.sent), w.join(p.received, q.received),
                             w.join(p.need, q.need))
            x, y, right, gap = w.value[a]
            _check(x == old and 0 <= y <= n and right in (0, 1) and gap in (0, 1))
            _check(i+1 < n or (not right and max(x, y) <= 1))
            _check(i or (x and y))
            sent = received = need = 0
            if x and right:
                # The only retained such triple is 011.
                _check(not gap and y == x+1 and gains < n)
                gains += 1
            else:
                sent = w.letter((right, max(x-1, 0), gap))
                if x:
                    _check(y in (0, 1))
                    need = w.letter((1-y, gains, gap))
                else:
                    _check(not gap and not gains)
                gains = 0
            if not x:
                # The amount received cannot tell zero and one apart on the left.
                received = w.letter((0, y, drop))
            elif y:
                received = w.letter((1, 0, 0))
            return _Site(y, gains, int(bool(x and not y)), int(x == n), x & 1,
                         sent, received, need)

        @cache
        def clock(b):
            if not b:
                return _Clock()
            if w.children[b]:
                p, q = (clock(z) for z in w.children[b])
                return _Clock(p.extra+q.extra, w.join(p.labels, q.labels),
                              w.join(p.gaps, q.gaps), w.join(p.delays, q.delays))
            l, c, d = w.value[b]
            _check(l in (0, 1) and 1 <= d <= n and 0 <= c <= n-d and (l or d == 1))
            h = c+d-1
            return _Clock(d-1, w.letter((l, c, int(h > 0))),
                          w.letter(h) if h else 0, w.letter(d) if l else 0)

        self.count, self.extra, self.site, self.clock = count, extra, site, clock

    def select(self, a, b, ticks):
        """Longest prefix fitting the horizon and the available discharge tape."""
        w = self.w

        def fits(k):
            r = self.count(w.slice(a, 0, k))
            return r <= w.size[b] and k+self.extra(w.slice(b, 0, r)) <= ticks

        lo, hi = 0, min(w.size[a], ticks)
        while lo < hi:
            mid = (lo+hi+1)//2
            if fits(mid):
                lo = mid
            else:
                hi = mid-1
        events = w.slice(a, 0, lo)
        return events, w.slice(b, 0, self.count(events))

    def prefix(self, data, ticks, *, unique=True):
        """Return the consumed lengths and the endpoint, or None on a failure."""
        w, n = self.w, self.n
        if type(ticks) is not int or ticks < 0:
            raise ValueError('bad prefix length')
        counts, tails = {}, []
        try:
            for i in range(n):
                a, b = self.select(data.get((i, 0), 0), data.get((i, 1), 0), ticks)
                counts[i, 0], counts[i, 1] = w.size[a], w.size[b]
                initial = n if i == 0 else 0
                local = self.site(i, a, initial, 0, 0)
                timing = self.clock(b)
                idle = ticks-w.size[a]-timing.extra
                _check(w.equal(local.need, timing.labels))
                _check(not idle or (0 < i < n-1 and local.x and idle < n))
                if not i and unique:
                    _check(local.roots == int(ticks > 0))
                if i+1 == n:
                    _check(not timing.extra)
                if i:
                    _check(w.equal(sent, local.received))
                    # A final 110 has no successor in this prefix yet.
                    delays = timing.delays
                    if local.drop:
                        _check(delays)
                        delays = w.slice(delays, 0, w.size[delays]-1)
                    _check(w.equal(gaps, delays))
                tails.append(Tail(local.x, local.gains, idle))
                sent, gaps = local.sent, timing.gaps
            return Frame(tuple(tails), counts, local.parity)
        except _Wrong:
            return None


class Idle:
    """Discover the two histories at each site from the packed input alone."""

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError('positive n required')
        w = self.words = Words()
        verify = self.verify = Verify(w, n)
        hist = self.histories = {(i, j): Predictor(w) for i in range(n) for j in (0, 1)}
        work = self.work = Work()
        tails = (Tail(n),)+(Tail(0),)*(n-1)
        time = parity = 0

        while not time or tails[0].x != n:
            work.rounds += 1
            base = {key: w.size[h.data] for key, h in hist.items()}
            trials = {key: c for key, h in hist.items() if (c := h.propose())}
            data = {key: h.data for key, h in hist.items()}
            for key, c in trials.items():
                text = data[key]
                data[key] = w.join(text, w.slice(text, c.start, c.start+c.length))

            # Every tick contributes a head event. A proposal at another
            # site may end before a long final wait, including inside it.
            lo, hi, best = time, w.size[data[0, 0]], None
            while lo < hi:
                mid = (lo+hi+1)//2
                frame = verify.prefix(data, mid)
                if frame is None:
                    hi = mid-1
                else:
                    lo, best = mid, frame
            if best is not None:
                exhausted = False
                for key, size in best.counts.items():
                    used = size-base[key]
                    if used:
                        c = trials[key]
                        hist[key].copy(c.start, used)
                        exhausted |= used == c.length
                work.copied += lo-time
                work.longest = max(work.longest, lo-time)
                time, tails, parity = lo, best.tails, best.parity
                if exhausted or tails[0].x == n:
                    continue

            # A spurious early event can disagree with an actual wait.
            # Within n ticks the real event exposes an incorrect letter.
            for _ in range(n):
                after, records = step(tails)
                charged = False
                for key, symbol in records.items():
                    h = hist[key]
                    index = w.size[h.data]
                    if index == w.size[data[key]] or w.at(data[key], index) != symbol:
                        charged = True
                    h.propose()  # Maintain phrase boundaries even in a literal run.
                    h.put(symbol)
                work.literals += 1
                time += 1
                parity ^= tails[-1].x & 1
                tails = after
                if charged or tails[0].x == n:
                    break
            else:
                raise AssertionError('no discrepancy in a full wait horizon')

        epsilon = parity if n > 1 else 0
        return dict(period=time, epsilon=epsilon, pulses=(1+epsilon)*time-n+1)


def reflected_timing(events, site, width):
    """Finite control for timing words of a known complete packed lap.

    This comparison helper uses literal lists. The counter need not know
    a complete lap or locate the reflected source during discovery.
    """
    clocks = []
    gains = 0
    previous_positive = False
    for x, y, right, gap in events:
        if x and right:
            gains += 1
            continue
        if x:
            clocks.append(Timing(int(not previous_positive), gains, x-gains))
        previous_positive = bool(x)
        gains = 0
    if not site:
        # The root is itself a 10 on the first edge. Its observed past
        # is empty even though its cyclic past includes the final ramp.
        assert clocks and clocks[0].duration == width
        return [Timing(0, 0, 1)] + clocks[:0:-1]
    return clocks[::-1]

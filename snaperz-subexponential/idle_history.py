"""Count using separate lists of inverse events and discharge timings.

A site is omitted when both neighbors and the site itself are positive.
The tapes do not have a common time index. See idle-history.md.
"""

from functools import cache
from typing import NamedTuple

from local_history import Predictor, Work, inverse
from local_history_words import Words


class Event(NamedTuple):
    occupied: int
    next_occupied: int
    right: int
    gap: int
    give: int


class Timing(NamedTuple):
    left: int
    gains: int
    duration: int


class Cargo(NamedTuple):
    fresh: int
    gains: int
    base: int


class Tail(NamedTuple):
    x: int
    gains: int = 0
    idle: int = 0
    fresh: int = 0


def step(tails):
    """Emit the records at one inverse tick, using the unfinished runs."""
    n = len(tails)
    row = tuple(t.x for t in tails)
    out = inverse(row)
    next_tails, records = [], {}
    for i, (x, gains, idle, fresh) in enumerate(tails):
        left = int(i > 0 and row[i-1] > 0)
        right = int(i+1 < n and row[i+1] > 0)
        if left and x and right:
            next_tails.append(Tail(x, gains, idle+1, fresh))
            continue
        gap = int(bool(x and not right and gains+idle))
        records[i, 0] = Event(int(x > 0), int(out[i] > 0), right, gap,
                              int(x > 1 and not right))
        if x and not right:
            records[i, 1] = Timing(left, gains, idle+1)
            records[i, 2] = Cargo(fresh, gains, x-gains)
        if not x or not right:
            fresh = int(not x and out[i] > 0)
        next_tails.append(Tail(out[i], gains+1 if x and right else 0, 0, fresh))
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
    fresh: int
    parity: int = 0
    sent: int = 0
    received: int = 0
    need: int = 0
    payload: int = 0


class _Clock(NamedTuple):
    extra: int = 0
    labels: int = 0
    gaps: int = 0
    delays: int = 0


class _Cargo(NamedTuple):
    labels: int = 0
    received: int = 0
    sent: int = 0
    roots: int = 0


class Frame(NamedTuple):
    tails: tuple
    counts: dict
    parity: int


class Verify:
    """Compare the event times across each edge without merging the tapes."""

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
            return int(e.occupied and not e.right)

        @cache
        def extra(b):
            if not b:
                return 0
            if w.children[b]:
                return sum(extra(c) for c in w.children[b])
            return max(0, w.value[b][2]-1)

        @cache
        def site(i, a, old, gains, drop, fresh):
            if not a:
                return _Site(old, gains, drop, fresh)
            if w.children[a]:
                l, r = w.children[a]
                p = site(i, l, old, gains, drop, fresh)
                q = site(i, r, p.x, p.gains, p.drop, p.fresh)
                return _Site(q.x, q.gains, q.drop, q.fresh, p.parity ^ q.parity,
                             w.join(p.sent, q.sent), w.join(p.received, q.received),
                             w.join(p.need, q.need), w.join(p.payload, q.payload))
            x, y, right, gap, give = w.value[a]
            _check(x == old and all(bit in (0, 1) for bit in (y, right, gap, give)))
            _check(i+1 < n or not (right or give))
            _check(i or (x and y))
            sent = received = need = payload = 0
            if x and right:
                # The only retained such triple is 011.
                _check(not (gap or give) and y and gains < n)
                gains += 1
            else:
                sent = w.letter((right, give, gap))
                if x:
                    need = w.letter((1-y, gains, gap))
                    payload = w.letter((fresh, gains, give))
                else:
                    _check(not (gap or gains or give))
                gains = 0
                fresh = int(not x and y)
            if not x:
                received = w.letter((0, y, drop))
            elif y:
                received = w.letter((1, 0, 0))
            return _Site(y, gains, int(bool(x and not y)), fresh, x,
                         sent, received, need, payload)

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

        @cache
        def cargo(b, initial):
            if not b:
                return _Cargo()
            if w.children[b]:
                left, right = w.children[b]
                p, q = cargo(left, initial), cargo(right, False)
                return _Cargo(w.join(p.labels, q.labels), w.join(p.received, q.received),
                              w.join(p.sent, q.sent), p.roots+q.roots)
            fresh, c, base = w.value[b]
            amount = c+base
            _check(fresh in (0, 1) and 1 <= base <= amount <= n)
            _check(fresh or base == (n if initial else 1))
            return _Cargo(w.letter((fresh, c, int(amount > 1))),
                          w.letter(base) if fresh else 0,
                          w.letter(amount-1) if amount > 1 else 0, int(amount == n))

        self.count, self.extra, self.site = count, extra, site
        self.clock, self.cargo = clock, cargo

    def select(self, a, b, h, ticks):
        """Longest prefix fitting the horizon and both discharge tapes."""
        w = self.w

        def fits(k):
            r = self.count(w.slice(a, 0, k))
            return r <= min(w.size[b], w.size[h]) and k+self.extra(w.slice(b, 0, r)) <= ticks

        lo, hi = 0, min(w.size[a], ticks)
        while lo < hi:
            mid = (lo+hi+1)//2
            if fits(mid):
                lo = mid
            else:
                hi = mid-1
        events = w.slice(a, 0, lo)
        n = self.count(events)
        return events, w.slice(b, 0, n), w.slice(h, 0, n)

    def prefix(self, data, ticks, *, unique=True):
        """Return the consumed lengths and the endpoint, or None on a failure."""
        w, n = self.w, self.n
        if type(ticks) is not int or ticks < 0:
            raise ValueError('bad prefix length')
        counts, tails = {}, []
        sent = gaps = passed = 0
        try:
            for i in range(n):
                a, b, h = self.select(data.get((i, 0), 0), data.get((i, 1), 0),
                                      data.get((i, 2), 0), ticks)
                counts[i, 0], counts[i, 1], counts[i, 2] = w.size[a], w.size[b], w.size[h]
                local = self.site(i, a, int(i == 0), 0, 0, 0)
                amounts = self.cargo(h, i == 0)
                _check(w.equal(local.payload, amounts.labels))
                timing = self.clock(b)
                idle = ticks-w.size[a]-timing.extra
                _check(w.equal(local.need, timing.labels))
                _check(not idle or (0 < i < n-1 and local.x and idle < n))
                if not i and unique:
                    _check(amounts.roots == int(ticks > 0))
                if i+1 == n:
                    _check(not timing.extra)
                base = n if not i and not ticks else 1
                if i:
                    _check(w.equal(sent, local.received))
                    if local.fresh:
                        _check(passed)
                        base = w.at(passed, w.size[passed]-1)
                        passed = w.slice(passed, 0, w.size[passed]-1)
                    _check(w.equal(passed, amounts.received))
                    # A final 110 has no successor in this prefix yet.
                    delays = timing.delays
                    if local.drop:
                        _check(delays)
                        delays = w.slice(delays, 0, w.size[delays]-1)
                    _check(w.equal(gaps, delays))
                value = base+local.gains if local.x else 0
                tails.append(Tail(value, local.gains, idle, local.fresh))
                sent, gaps, passed = local.sent, timing.gaps, amounts.sent
            return Frame(tuple(tails), counts, local.parity)
        except _Wrong:
            return None


class Idle:
    """Discover the histories at each site from the packed input alone."""

    synchronous = False
    tapes = 3
    verifier = Verify
    advance = staticmethod(step)

    @staticmethod
    def horizon(words, data, time, base):
        return words.size[data[0, 0]]

    def probe(self, data, ticks, time, tails, parity):
        return self.verify.prefix(data, ticks)

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError('positive n required')
        w = self.words = Words()
        verify = self.verify = self.verifier(w, n)
        hist = self.histories = {(i, j): Predictor(w) for i in range(n) for j in range(self.tapes)}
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

            # The head tape bounds elapsed time. Individual proposals
            # can end before a final wait or inside it.
            lo, hi, best = time, self.horizon(w, data, time, base), None
            while lo < hi:
                mid = (lo+hi+1)//2
                frame = self.probe(data, mid, time, tails, parity)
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
                after, records = self.advance(tails)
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
                if self.synchronous and hasattr(verify, 'refine'):
                    # Every tape emitted its correct prediction. The
                    # conservative test rejected an actual one-tick extension.
                    verify.refine()
                    break
            else:
                if not hasattr(verify, 'refine'):
                    raise AssertionError('no discrepancy in a full wait horizon')
                # With asynchronous tapes a spurious event may stay hidden
                # for n ticks. All matched, so refine the conservative test.
                verify.refine()

        epsilon = parity if n > 1 else 0
        return {"period": time, "epsilon": epsilon, "pulses": (1+epsilon)*time-n+1}


class Synchronous(Idle):
    """Emit one letter on every tape at every tick."""

    synchronous = True

    @staticmethod
    def horizon(words, data, time, base):
        return min(words.size[word] for word in data.values())

    def probe(self, data, ticks, time, tails, parity):
        # All tapes are synchronous. For a short offer, compare from the
        # last certified endpoint instead of rechecking the entire lap.
        n = len(tails)
        if ticks-time > n:
            return super().probe(data, ticks, time, tails, parity)
        w = self.words
        if any(w.size[word] < ticks for word in data.values()):
            return None
        for t in range(time, ticks):
            if t and tails[0].x == n:
                return None
            parity ^= tails[-1].x & 1
            tails, symbols = self.advance(tails)
            if any(w.at(data[key], t) != value for key, value in symbols.items()):
                return None
        return Frame(tails, dict.fromkeys(data, ticks), parity)


def reflected_cargo(timings, site, width):
    """The amount records from reversing a complete packed timing tape."""
    values = [Cargo(*t) for t in reversed(timings)]
    if not site:
        values = [Cargo(0, 0, width)] + values[:-1]
    return values

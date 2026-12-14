"""Advance an isolated Catalan strip with two learned collision clocks."""

from functools import cache, partial
from itertools import accumulate, pairwise

from crossing_duality import retiming_word
from idle_history import Tail
from local_history import Predictor, Work
from local_history_words import Words
from rank_mask_clock import Verify, masks, step
from rank_power_words import PowerRelation
from rank_strip_queries import Arc
from snaperz import sweep


def _positions(row):
    return tuple(i for i, count in enumerate(row) for _ in range(count))


def _dual(row):
    """Reverse time while keeping the position of the final particle."""
    for _ in range(len(row) - 1):
        row = sweep(row)
    return retiming_word(row)


class StripVerify(Verify):
    """Use X(t) in inverse time and Y(t) in forward time, starting at y."""

    def __init__(self, words, y, height, depth=2, width=None):
        n = len(y)
        super().__init__(words, n)
        self.height = height
        self.relation = partial(PowerRelation, depth=depth, width=width)
        ramp = []
        for i in range(n):
            ramp.append(masks(y))
            if i+1 < n:
                y = sweep(y)
        self.ramp = [words.build(bits) for bits in zip(*ramp, strict=True)]
        x = retiming_word(y)
        self.start = tuple(map(Tail, x))
        offsets = {}
        for j, p in enumerate(accumulate(x), start=1):
            if j == n:
                break
            d = n - p
            label = words.at(self.mark(self.ramp[j])[0], d)
            assert label.bit == 0
            offsets[j] = label.rank, label.ends ^ int(bool(x[j]))
        read = self.read

        @cache
        def shifted(j, a, b):
            if 0 < j < n:
                rank, ends = offsets[j]
                a = a._replace(rank=(a.rank+rank) % self.modulus, ends=a.ends ^ ends)
            return read(j, a, b)

        self.read = shifted

    def allowed(self, i, a, b, c, d, *, exclude_root=False):
        if not super().allowed(i, a, b, c, d):
            return False
        return i+1 != self.height or self.read(i+1, c, d).mass == self.n

    def segment(self, data, ticks, start=0):
        """Test a prefix, given verified data before start, allowing a hit at ticks."""
        if not ticks:
            return self.start
        frame = self.prefix(data, ticks, unique=False, start=start)
        return frame.tails if frame is not None else None

    def read_row(self, hist, t):
        """Recover an inverse row strictly inside an already certified history."""
        w = self.w
        masses = [0]
        for j in range(1, self.n):
            ordinary = self.mark(hist[j, 0].data)[0]
            reflected = self.mark(w.join(self.ramp[j], hist[j, 1].data))[0]
            a, b = w.at(ordinary, t), w.at(self.look(reflected), t)
            masses.append(self.read(j, a, b).mass)
        masses.append(self.n)
        return tuple(v-u for u, v in pairwise(masses))


class ClockPowers:
    """A clipped-power backend for rank_strip_queries.StripCounter."""

    def __init__(self, depth=2, width=None):
        self.depth, self.width = depth, width
        self.calls = 0
        self.cycles = 0
        self.work = Work()

    def advance(self, x, ticks, height):
        """x is the list of particle positions. Clip on the last rank."""
        if not x or height <= x[-1] or ticks < 0:
            raise ValueError("use a nonempty strip starting below the clipping height")
        n = len(x)
        self.calls += 1
        if n == 1 or not ticks:
            return Arc(ticks, x)
        y = [0] * n
        for position in x:
            y[position] += 1
        height = min(n, height)
        w = Words()
        verify = StripVerify(w, tuple(y), height, self.depth, self.width)
        work = self.work
        tails = verify.start
        hist = {(i, j): Predictor(w) for i in range(n) for j in range(2)}
        seen = {}
        time = 0
        while time < ticks and not any(t.x for t in tails[height:]):
            if tails in seen:
                self.cycles += 1
                phase = seen[tails]
                target = phase + (ticks-phase) % (time-phase)
                return Arc(ticks, _positions(_dual(verify.read_row(hist, target))))
            seen[tails] = time
            work.rounds += 1
            trials = {key: h.propose() for key, h in hist.items()}
            limit = min(ticks - time, min(c.length if c else 0 for c in trials.values()))
            data = {}
            if limit:
                for key, h in hist.items():
                    source = trials[key].start
                    data[key] = w.join(h.data, w.slice(h.data, source, source+limit))
            lo, hi, best = 0, limit, None
            while lo < hi:
                mid = (lo + hi + 1)//2
                if mid <= n:
                    result = tails
                    for t in range(time, time+mid):
                        if any(z.x for z in result[height:]):
                            result = None
                            break
                        result, letters = step(result)
                        if any(w.at(data[key], t) != v for key, v in letters.items()):
                            result = None
                            break
                else:
                    result = verify.segment(data, time+mid, start=time)
                if result is None:
                    hi = mid-1
                else:
                    lo, best = mid, result
            if best is not None:
                for key, h in hist.items():
                    h.copy(trials[key].start, lo)
                tails = best
                time += lo
                work.copied += lo
                work.longest = max(work.longest, lo)
                if lo == limit or any(t.x for t in tails[height:]):
                    continue
            after, records = step(tails)
            if limit and all(w.at(data[key], time) == value for key, value in records.items()):
                verify.refine()
            for key, h in hist.items():
                h.propose()
                h.put(records[key])
            work.literals += 1
            tails, time = after, time+1
        return Arc(time, _positions(_dual(tuple(t.x for t in tails))))

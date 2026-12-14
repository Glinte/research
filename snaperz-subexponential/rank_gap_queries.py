"""Grow root prefix covers. Predict one isolated suffix at a time."""

from functools import cache
from typing import NamedTuple

from local_history import History, Work, messages
from local_history_words import Words
from rank_cover import contacts, step
from rank_gap_word import first
from rank_merge import Merge, Run
from snaperz import sweep


def agree(histories, starts, length, output):
    """Check proposed ordinary outputs with the inverse flow equation."""
    w = histories[0].words
    if any(w.at(h.data, a) != c for h, a, c in zip(histories, starts, messages(output))):
        return 0
    good = length
    for i, left in enumerate(histories[:-1]):
        a, b = starts[i:i+2]
        good = w.common(left.right, a, histories[i+1].own, b, good)
        if good <= 1:
            return good
        # The flow *at* a later output recovers the preceding output.
        good = 1+w.common(left.flow, a+1, left.flow, b+1, good-1)
    return good


def reached(end, active):
    """Recover the contact union from the final row and ever-active sites."""
    mask = 0
    for i in range(1, len(end)):
        between = (1 << end[i])-1
        between &= -1 << (end[i-1]+1)
        if not between & ~active:
            mask |= 1 << i
    return mask


class Suffix:
    """Independent ordinary evolution from a known suffix input.

    Width is the absolute parent rank bound. Only its last site's parity
    matters. The first call to grow creates the ropes.
    """

    def __init__(self, row, width):
        self.row = row
        self.width = width
        self.length = 0
        self.words = None

    def _init(self):
        self.base = self.row[0]
        cell = [0]*(self.width-self.base)
        for v in self.row:
            cell[v-self.base] += 1
        self.cell = tuple(cell)
        self.words = Words()
        self.ones = {0: 0}
        self.tapes = [History(self.words) for _ in cell]

    def _at(self, pos):
        return tuple(self.words.at(h.data, pos)//2 for h in self.tapes)

    def grow(self, work):
        """One unbounded simultaneous predictor round, always making progress."""
        if self.words is None:
            self._init()
        work.rounds += 1
        output = sweep(self.cell)
        trials = [h.propose() for h in self.tapes]
        if all(trials):
            starts = [c.start for c in trials]
            length = min(c.length for c in trials)
            good = agree(self.tapes, starts, length, output)
            if good:
                self.cell = tuple(
                    self.words.at(h.data, a+good-1)//2 for h, a in zip(self.tapes, starts))
                for h, a in zip(self.tapes, starts):
                    h.copy(a, good)
                self.length += good
                work.copied += good
                work.longest = max(work.longest, good)
                if good == length:
                    return
                output = sweep(self.cell)
            work.conflicts += 1
        for h, code in zip(self.tapes, messages(output)):
            h.put(code)
        work.literals += 1
        self.length += 1
        self.cell = output

    def _count(self, node):
        if node not in self.ones:
            parts = self.words.children[node]
            self.ones[node] = (sum(self._count(a) for a in parts) if parts
                               else self.words.value[node])
        return self.ones[node]

    def read(self, ticks):
        """Known end, peak, terminal bit on inputs and rank-contact union."""
        if not ticks:
            return Run(0, self.row), 0
        assert ticks <= self.length
        end = tuple(j for j, v in enumerate(self._at(ticks-1), self.base) for _ in range(v))
        active = 0
        for j, h in enumerate(self.tapes, self.base):
            if self._count(self.words.slice(h.own, 0, ticks)):
                active |= 1 << j
        last = self.width-1
        count = self._count(self.words.slice(self.tapes[-1].own, 0, ticks-1))
        parity = ((count+int(self.row[-1] == last)) % 2) << last
        return Run(ticks, end, active.bit_length()-1, parity), reached(end, active)


class Frame(NamedTuple):
    prefix: Run
    seen: int
    left: tuple
    right: Suffix | None


class Request(NamedTuple):
    ticks: int
    row: tuple
    local: int
    right: Suffix | None = None

    def shift(self, offset):
        return self._replace(ticks=self.ticks+offset)


class Queries(Merge):
    """Use Merge's cover powers and packed return loop with one growing prefix."""

    def __init__(self):
        super().__init__()
        self.predictions = Work()

    def _frames(self, x):
        if x not in self.frames:
            self.frames[x] = [Frame(Run(0, x), 0, x[:1], Suffix(x[1:], len(x)))]
        return self.frames[x]

    def _read(self, x, ticks):
        self.work.reads += 1
        if not ticks:
            return Run(0, x)
        if len(x) == 1:
            return Run(ticks, x, 0, ticks % 2)
        before = self._known(x, ticks, None)
        if before is not None:
            if before.ticks == ticks:
                return before
            x, ticks = before.end, ticks-before.ticks
        frame = next(f for f in reversed(self._frames(x)) if f.prefix.ticks <= ticks)
        result = frame.prefix
        if ticks > result.ticks:
            age = ticks-result.ticks
            left = self._read(frame.left, age)
            right, _ = frame.right.read(age)
            result = result.then(right._replace(end=left.end+right.end))
        return before.then(result) if before is not None else result

    def _pending(self, x, ticks):
        """Look ahead only through already certified pieces. Outer joins win ties."""
        self.work.forecasts += 1
        if len(x) == 1 or ticks <= 0:
            return None
        before = self._known(x, ticks, None)
        offset = 0
        if before is not None:
            x, offset = before.end, before.ticks
            ticks -= offset
        if not ticks or x in self.cache:
            return None
        frame = self._frames(x)[-1]
        age = ticks-frame.prefix.ticks
        if age <= 0:
            return None
        left, right = frame.left, frame.right
        pending = self._pending(left, min(age, right.length+1))
        if pending is None and age > right.length:
            pending = Request(right.length+1, x, frame.prefix.ticks+right.length+1, right)
        limit = pending.ticks-1 if pending else age
        threshold = right.row[0]-1
        hit = None
        if limit and self._read(left, limit).peak >= threshold:
            low, high = 0, limit
            while high-low > 1:
                mid = (low+high)//2
                if self._read(left, mid).peak >= threshold:
                    high = mid
                else:
                    low = mid
            hit = high
        elif pending:
            self.work.sweeps += 1
            if step(self._read(left, limit).end)[-1] >= threshold:
                self.work.ties += 1
                hit = pending.ticks
        if hit is not None:
            local = frame.prefix.ticks+hit
            return Request(offset+local, x, local)
        return pending.shift(offset+frame.prefix.ticks) if pending else None

    def _merge(self, event):
        if event.right is not None:
            event.right.grow(self.predictions)
            return
        self.work.merges += 1
        x, t = event.row, event.local
        history = self._frames(x)
        frame = history[-1]
        age = t-frame.prefix.ticks
        assert age > 0
        left = self._read(frame.left, age-1)
        right, mask = frame.right.read(age-1)
        after = step(left.end+right.end)
        self.work.sweeps += 1
        seen = frame.seen | (mask << len(frame.left)) | contacts(after)
        new = first(after, seen)
        assert len(new) > len(frame.left)
        parity = right.parity ^ ((1 << (len(x)-1)) if right.end[-1] == len(x)-1 else 0)
        run = frame.prefix.then(Run(age, after, max(right.peak, after[-1]), parity))
        tail = None if new == after else Suffix(after[len(new):], len(x))
        history.append(Frame(run, seen, new, tail))
        if tail is None:
            self.cache[x] = [run]

    def site_words(self, n):
        """Return a Words instance and n roots for ordinary outputs 1 through p."""
        period = self.packed(n)['period']
        w = Words()

        @cache
        def repeat(value, ticks):
            if ticks <= 1:
                return w.letter(value) if ticks else 0
            return w.join(repeat(value, ticks//2), repeat(value, ticks-ticks//2))

        @cache
        def convert(right, node):
            if not node:
                return 0
            parts = right.words.children[node]
            if not parts:
                return w.letter(right.words.value[node]//2)
            return w.join(*(convert(right, j) for j in parts))

        def join(a, b):
            return tuple(w.join(u, v) for u, v in zip(a, b, strict=True))

        def frames(x, ticks):
            result = (0,)*len(x)
            history = self.frames[x]
            for i, frame in enumerate(history):
                if ticks == frame.prefix.ticks:
                    return result
                nxt = history[i+1].prefix if i+1 < len(history) else None
                full = nxt and nxt.ticks <= ticks
                age = (nxt.ticks-1 if full else ticks)-frame.prefix.ticks
                if age:
                    left = query(frame.left, age)
                    right = frame.right
                    q = right.base
                    prefix = left[:q]+(repeat(0, age),)*max(0, q-len(left))
                    suffix = tuple(convert(right, right.words.slice(h.data, 0, age))
                                   for h in right.tapes)
                    result = join(result, prefix+suffix)
                if not full:
                    return result
                result = join(result, tuple(w.letter(nxt.end.count(j)) for j in range(len(x))))
            raise AssertionError('missing final frame')

        @cache
        def power(x, level):
            if not level:
                return frames(x, self.cache[x][0].ticks)
            middle = self.cache[x][level-1].end
            return join(power(x, level-1), power(middle, level-1))

        @cache
        def query(x, ticks):
            if len(x) == 1:
                return (repeat(1, ticks),)
            result = (0,)*len(x)
            # Use only already completed links. One partial link can remain.
            self._known(x, ticks, None)
            for level in reversed(range(ticks.bit_length())):
                links = self.cache.get(x, ())
                if level < len(links) and links[level].ticks <= ticks:
                    result = join(result, power(x, level))
                    ticks -= links[level].ticks
                    x = links[level].end
            return join(result, frames(x, ticks)) if ticks else result

        return w, query((0,)*n, period)

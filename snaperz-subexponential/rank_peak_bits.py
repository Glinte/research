"""Count from adjacent position paths with one bit on short completed peaks."""

from typing import NamedTuple

from carry_return_linear import first_nonzero
from level_history import Check, Clocks, Frame
from rank_history import sweep


class Run(NamedTuple):
    site: int
    stays: int = 0
    entered_up: bool = False
    past: tuple = ()
    marked: bool = False

    def update(self, site, mark, n, radius):
        if site != self.site:
            past = ()
            if radius:
                past = (self.past+(self.site,)*min(radius, self.stays+1))[-radius:]
            return Run(site, 0, site > self.site, past)
        return self._replace(stays=min(max(n, radius), self.stays+1),
                             marked=self.marked or mark)


class Strip(NamedTuple):
    left: Run
    right: Run


class Record(NamedTuple):
    old: Strip
    new: Strip


def root(n):
    return (Strip(Run(0), Run(0)),)*(n-1)


def cuts(n):
    """Zero-based indices of strips whose right particle could have either stay."""
    return range(1, n-2, 1 if n % 2 else 2)


def peak(old, new, n):
    if old.entered_up and new.site < old.site and 0 < old.stays < n:
        return old.site, old.stays, old.past


def advance(row, radius=0):
    """Stop at a packed return. Adjacent strips share one rank."""
    positions = (0,)+tuple(a.right.site for a in row)
    after, _ = sweep(positions)
    n = len(after)
    if not after[-1]:
        return root(n), {}
    out, records = [], {}
    active = cuts(n)
    for j, a in enumerate(row):
        left = a.left.update(after[j], a.right.site > a.left.site, n, radius)
        right = a.right.update(after[j+1], after[j] == a.right.site, n, radius)
        if j in active:
            key = peak(a.right, right, n)
            if key is not None:
                records[j, *key] = int(not (a.right.marked or row[j+1].left.marked))
        b = Strip(left, right)
        out.append(b)
        records[j] = Record(a, b)
    return tuple(out), records


def discontinuity(a, b):
    if a.new != b.old:
        return 1


def left_run(rec):
    return rec.new.left[:-1]


def right_run(rec):
    return rec.new.right[:-1]


def selected(side, n, key):
    def project(rec):
        if side == 'right':
            x, y = rec.old.right, rec.new.right
            if peak(x, y, n) == key:
                return int(x.marked)
        else:
            x, y = rec.old.left, rec.new.left
            if peak(x, y, n) == key:
                return int(x.marked)-1
    return project


class Verify(Check):
    """Offers consist of earlier genuine letters, possibly in the wrong order."""

    def __init__(self, words):
        super().__init__(words)
        self.filters = {}
        self.keys = {}

    def horizon(self, size, offers):
        return min(self.w.size[offers[j]] for j in range(size))

    def projection(self, word, side, n, key):
        tag = side, n, key
        if tag not in self.filters:
            self.filters[tag] = selected(*tag)
        return self.image(word, self.filters[tag])

    def peaks(self, word, n):
        """Only contexts actually present in a proposed strip need clocks."""
        tag = word, n
        if tag not in self.keys:
            if self.w.children[word]:
                a, b = self.w.children[word]
                found = self.peaks(a, n) | self.peaks(b, n)
            else:
                rec = self.w.value[word]
                key = peak(rec.old.right, rec.new.right, n)
                found = set() if key is None else {key}
            self.keys[tag] = found
        return self.keys[tag]

    def prefix(self, first, offers, ticks):
        w = self.w
        size = sum(type(key) is int for key in first)
        n = size+1
        row, counts, words = [], {}, []
        for j in range(size):
            word = offers.get(j, 0)
            if w.size[word] < ticks or w.at(word, 0) != first[j]:
                return None
            x = w.slice(word, 0, ticks)
            if self.image(x, discontinuity, True):
                return None
            words.append(x)
            row.append(w.at(x, ticks-1).new)
            counts[j] = ticks

        active = cuts(n)
        for j in range(size-1):
            x, z = words[j:j+2]
            if not w.equal(self.image(x, right_run), self.image(z, left_run)):
                return None
            if j not in active:
                continue
            # The last run may still be open. It includes the prefix
            # before this offer, because the records carry the two flags.
            if row[j].right.marked and row[j+1].left.marked:
                return None
            for key in self.peaks(x, n):
                a = self.projection(x, 'right', n, key)
                count = w.size[a]
                b = self.projection(z, 'left', n, key)
                clock = (j, *key)
                c = offers.get(clock, 0)
                if w.size[c] < count:
                    return None
                c = w.slice(c, 0, count)
                if first_nonzero(w, (a, b, c)) != count:
                    return None
                counts[clock] = count
        return Frame(tuple(row), counts)


class PeakBits(Clocks):
    checker = Verify

    def step(self, row):
        return advance(row, self.radius)

    def packed(self, n, radius=0):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        if type(radius) is not int or radius < 0:
            raise ValueError("nonnegative integer radius required")
        self.radius = radius
        p = self.discover(root(n))
        epsilon = 0
        if p % 2 == 0:
            last = self.histories[n-2].data
            epsilon = int(self.words.at(last, p//2-1).new.right.site == n-1)
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)

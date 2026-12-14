"""Count even laps with gap histories alone. See paired-verify-colors.md."""

from functools import lru_cache
from operator import neg

from level_history import Check
from paired_gap import Gaps, Record, Verify, frame, free_term, initial


def contexts(w, word, radius):
    """Emit the centered neighborhoods of the current gaps, with end padding."""
    r = radius
    x = Check(w).image(word, lambda g: g.now)
    if not r:
        return Check(w).image(x, lambda v: (v,))
    x = w.join(w.join(w.build([-2]*r), x), w.build([-3]*r))

    @lru_cache(None)
    def windows(y):
        if w.size[y] <= 2*r:
            return 0
        a, b = w.children[y]
        lo = max(0, w.size[a]-2*r)
        hi = min(w.size[y], w.size[a]+2*r)
        seam = tuple(w.at(y, k) for k in range(lo, hi))
        middle = w.build(seam[k:k+2*r+1] for k in range(len(seam)-2*r))
        return w.join(w.join(windows(a), middle), windows(b))

    return windows(x)


class Retry(Exception):
    """Too many mixed windows at this radius."""


class Mixed(Exception):
    """A component varies on both sides, so this test is inconclusive."""


def product(w, x, y, r):
    """Split [x center = 1] [y center = 0] into two separate grammars."""
    parent = {}

    def color(v):
        root = parent.setdefault(v, v)
        while root != parent[root]:
            root = parent[root]
        parent[v] = root
        return root

    k, n = 0, w.size[x]
    while k < n:
        project = Check(w).image
        a = project(x, lambda c: color((0, c)))
        b = project(y, lambda c: color((1, c)))
        k += w.common(a, k, b, k, n-k)
        if k == n:
            break
        parent[w.at(a, k)] = w.at(b, k)
        k += 1

    bits = {}
    for side, c in parent:
        pair = bits.setdefault(color((side, c)), [set(), set()])
        pair[side].add(int(c[r] == 1-side))
        if min(map(len, pair)) == 2:
            raise Mixed

    def left(c):
        return int(c[r] == 1 and bits[color((0, c))][1] == {1})

    def right(c):
        a, b = bits[color((1, c))]
        return int(c[r] == 0 and len(b) == 2 and a == {1})

    project = Check(w).image
    return project(x, left), project(y, right)


def gap_frame(state):
    row, successor = frame(state, False)
    return {k: v for k, v in row.items() if k[0] == 'gap'}, successor


class Colors(Verify):
    def __init__(self, words, m):
        super().__init__(words, m, False)
        self.budget = 1

    def laws(self, offers, ticks):
        w = self.w
        gaps = [offers['gap', j] for j in range(self.m)]
        boxes = [None] + [contexts(w, x, self.budget-1) for x in gaps[1:]]
        previous = []
        for j in range(1, self.m):
            current = []
            if j < self.m-1:
                current = product(w, boxes[j], boxes[j+1], self.budget-1)
            yield [self.image(gaps[j], Record.residual),
                   self.image(gaps[j-1], free_term), *previous, *current]
            previous = [self.image(x, neg) for x in current]

    def agree(self, first, offers, ticks):
        def visit(lo, hi, actual):
            piece = {k: self.w.slice(x, lo, hi) for k, x in offers.items()}
            try:
                return lo + Verify.agree(self, actual, piece, hi-lo)
            except Mixed:
                pass

            nonlocal remaining
            if not remaining:
                raise Retry
            remaining -= 1
            mid = (lo+hi)//2
            good = visit(lo, mid, actual)
            if good < mid:
                return good
            next_frame, _ = gap_frame(self.after(offers, mid-1))
            return visit(mid, hi, next_frame)

        while True:
            remaining = self.budget
            try:
                return visit(0, ticks, first)
            except Retry:
                self.budget *= 2


class GapColors(Gaps):
    frame = staticmethod(gap_frame)

    def packed(self, n):
        if type(n) is not int or n < 2 or n % 2:
            raise ValueError('positive even width required')
        self.reset()
        self.m = m = n//2
        self.verify = Colors(self.words, m)
        p = self.discover(initial(m))
        middle = [self.words.at(self.histories[key].data, p//2)
                  for key in self.return_keys()]
        last = int(middle[0].free < 0)+2*sum(g.now for g in middle[1:])
        epsilon = int(last == 3*m-2)
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)


def checks():
    from random import Random

    from local_history_words import Words
    from snaperz import reference_count

    for n in range(2, 19, 2):
        counter = GapColors()
        result = counter.packed(n)
        assert result == reference_count(n)
        assert all(k[0] == 'gap' for k in counter.histories)

    def lap(m):
        state = initial(m)
        rows = []
        while True:
            row, state = gap_frame(state)
            rows.append(row)
            if state == initial(m):
                return rows

    w = Words()
    rows = lap(8)
    verify = Colors(w, 8)
    proposal = {}
    for key in rows[0]:
        end = 90 if key[1] == 7 else 296
        proposal[key] = w.build(rows[t][key] for t in range(end-6, end+1))
    assert verify.agree(rows[388], proposal, 7) == 6

    rng = Random(973)
    for _ in range(50):
        length = rng.randrange(2, 60)
        start = rng.randrange(len(rows)-length)
        stop = rng.randrange(1, length)
        offers = {}
        expected = length
        for key in rows[0]:
            src = start if rng.randrange(3) else rng.randrange(len(rows)-length)
            data = [rows[(start if t < stop else src)+t][key] for t in range(length)]
            offers[key] = w.build(data)
            for t, value in enumerate(data):
                if value != rows[start+t][key]:
                    expected = min(expected, t)
                    break
        assert verify.agree(rows[start], offers, length) == expected

    rows = lap(4)
    verify = Colors(w, 4)
    offers = {key: w.build(row[key] for row in rows) for key in rows[0]}
    for _ in range(24):
        offers = {key: w.join(x, x) for key, x in offers.items()}
    ticks = len(rows) << 24
    assert verify.agree(rows[0], offers, ticks) == ticks
    key = 'gap', 3
    x = offers[key]
    wrong = next(row[key] for row in rows if row[key] != rows[-1][key])
    offers[key] = w.join(w.slice(x, 0, ticks-1), w.letter(wrong))
    assert verify.agree(rows[0], offers, ticks) == ticks-1
    print('Gap-only counter checked through width 18 and on', ticks, 'compressed frames.')


if __name__ == '__main__':
    checks()

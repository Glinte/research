"""Count even laps by fitting nonblocking contacts. See paired-factor-drift.md."""

from functools import lru_cache

from carry_return_linear import first_nonzero
from level_history import Check
from paired_gap import Gaps, Verify, broken, frame, initial, phase_error


def label_zeros(w, sequence, r, modulus):
    """Keep the incoming residue of the number of earlier zero gaps."""
    @lru_cache(None)
    def visit(x, bit):
        if not w.children[x]:
            c = w.value[x]
            return w.letter(c+(bit,)), (bit + int(c[r].now == 0)) % modulus
        a, b = w.children[x]
        left, middle = visit(a, bit)
        right, after = visit(b, middle)
        return w.join(left, right), after

    return visit(sequence, 0)[0]


def boxes(w, word, r, modulus=1):
    """Emit radius-r contexts of individual gap records, with end padding."""
    if not r:
        return label_zeros(w, Check(w).image(word, lambda g: (g,)), r, modulus)
    x = w.join(w.join(w.build([-2]*r), word), w.build([-3]*r))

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

    return label_zeros(w, windows(x), r, modulus)


class Mixed(Exception):
    """No suitable decomposition on the block."""


class Retry(Exception):
    """Need a larger bisection budget."""


class Bits:
    """Left bits and complemented right bits are equal on a positive sum."""

    def __init__(self):
        self.parent = {}

    def root(self, v):
        while v in self.parent:
            p = self.parent[v]
            self.parent[v] = self.parent.get(p, p)
            v = self.parent[v]
        return v

    def equal(self, a, b):
        a, b = self.root(a), self.root(b)
        if a != b:
            if a in (0, 1):
                if b in (0, 1):
                    raise Mixed
                a, b = b, a
            self.parent[a] = b

    def bit(self, v):
        return int(self.root(v) == 1)

    def require(self, left, right, value):
        if value == 0:
            self.equal(left, 0)
            self.equal(right, 1)
        elif value == 1:
            self.equal(left, right)
        else:
            raise Mixed


def gap_frame(state):
    row, successor = frame(state, False)
    return {k: v for k, v in row.items() if k[0] == 'gap'}, successor


def fit(w, data, r):
    """Fit the linear equations on record contexts. Return learnt assignments."""
    m = len(data)
    bits = Bits()

    def left(j, c):
        return ('L', j, c) if 0 < j < m-1 and c[r].free < 0 else 0

    def right(j, c):
        return ('R', j, c) if j > 1 and c[r].now == 0 else 1

    def positive(j, c):
        return c[r].free + bits.bit(left(j, c))

    def negative(j, c):
        return int(j > 1 and c[r].now == 0) * bits.bit(right(j, c))

    def middle(j, c):
        g = c[r]
        return g.after - 2*g.now + g.prior - positive(j, c) - negative(j, c)

    while True:
        bad = w.size[data[0]]
        for j in range(1, m):
            image = Check(w).image
            terms = [image(data[j-1], lambda c, j=j: positive(j-1, c)),
                     image(data[j], lambda c, j=j: middle(j, c))]
            if j < m-1:
                terms.append(image(data[j+1], lambda c, j=j: negative(j+1, c)))
            pos = first_nonzero(w, terms)
            if pos < bad:
                bad = pos
                break
        else:
            return bits
        # The acceleration at index 0 is fixed. Differences determine all
        # others, hence also the required sums, even at an incorrect frame.
        cols = [w.at(x, bad) for x in data]
        accel = cols[0][r].free
        for j in range(1, m):
            g = cols[j][r]
            accel += g.after - 2*g.now + g.prior
            if j < m-1:
                h = cols[j+1][r]
                bits.require(left(j, cols[j]), right(j+1, cols[j+1]),
                             accel-g.free+int(h.now == 0))
            elif accel != g.free:
                raise Mixed


class Drift(Verify):
    def __init__(self, words, m):
        super().__init__(words, m, False)
        self.budget = 1
        self.delay = (3*m+3)*m

    def test(self, first, offers, ticks):
        w = self.w
        gaps = [offers['gap', j] for j in range(self.m)]
        if any(w.at(x, 0) != first['gap', j] for j, x in enumerate(gaps)):
            return 0
        if ticks == 1:
            return 1
        for j, x in enumerate(gaps):
            errors = self.image(x, broken if j else phase_error, pairs=True)
            if first_nonzero(w, [errors]) != ticks-1:
                raise Mixed
        r = self.budget-1
        fit(w, [boxes(w, x, r, self.budget) for x in gaps], r)
        # A spurious nonblocking contact would force overflow within delay.
        start = max(1, ticks-self.delay)
        state = self.after(offers, start-1)
        for t in range(start, ticks):
            frame, state = gap_frame(state)
            if any(w.at(x, t) != frame['gap', j] for j, x in enumerate(gaps)):
                return t
        return ticks

    def agree(self, first, offers, ticks):
        def visit(lo, hi, actual):
            piece = {k: self.w.slice(x, lo, hi) for k, x in offers.items()}
            try:
                return lo + self.test(actual, piece, hi-lo)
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


class GapDrift(Gaps):
    frame = staticmethod(gap_frame)

    def packed(self, n):
        if type(n) is not int or n < 2 or n % 2:
            raise ValueError('positive even width required')
        self.reset()
        self.m = m = n//2
        self.verify = Drift(self.words, m)
        p = self.discover(initial(m))
        middle = [self.words.at(self.histories[key].data, p//2)
                  for key in self.return_keys()]
        last = int(middle[0].free < 0)+2*sum(g.now for g in middle[1:])
        epsilon = int(last == 3*m-2)
        return {"period": p, "epsilon": epsilon, "pulses": (1+epsilon)*p-n+1}


def checks():
    from random import Random

    from local_history_words import Words
    from snaperz import reference_count

    def lap(m):
        state = initial(m)
        rows = []
        while True:
            row, state = gap_frame(state)
            rows.append(row)
            if state == initial(m):
                return rows

    for n in range(2, 19, 2):
        counter = GapDrift()
        assert counter.packed(n) == reference_count(n)
        assert all(k[0] == 'gap' for k in counter.histories)

    # A spurious nonblocking contact passes the linear tests alone.
    rows = lap(5)
    wrong = rows[8].copy()
    for i, after in ((3, 2), (4, 1)):
        key = 'gap', i
        wrong[key] = wrong[key]._replace(after=after)
        assert any(row[key] == wrong[key] for row in rows)
    w = Words()
    offers = {key: w.build([value, wrong[key]]) for key, value in rows[7].items()}
    fit(w, [boxes(w, x, 1) for x in offers.values()], 1)
    verify = Drift(w, 5)
    verify.budget = 2
    assert verify.test(rows[7], offers, 2) == 1

    # Compare independently switched past offsets at the first incorrect frame.
    rows = lap(8)
    verify = Drift(w, 8)
    rng = Random(21)
    for _ in range(40):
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

    # A long compressed prefix with the spurious update as its final frame.
    rows = lap(5)
    verify = Drift(w, 5)
    length = len(rows) << 22
    offers = {}
    for key in rows[0]:
        x = w.build(row[key] for row in rows)
        for _ in range(22):
            x = w.join(x, x)
        offers[key] = w.join(x, w.slice(x, 0, 9))
    assert verify.agree(rows[0], offers, length+9) == length+9
    for i in (3, 4):
        key = 'gap', i
        offers[key] = w.join(w.slice(offers[key], 0, length+8), w.letter(wrong[key]))
    assert verify.agree(rows[0], offers, length+9) == length+8
    print('Checked through width 18 and on', length+9, 'compressed frames.')


if __name__ == '__main__':
    checks()

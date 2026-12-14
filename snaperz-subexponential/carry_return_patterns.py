"""Count the packed orbit with individual binary indicators for Fredkin windows."""

from operator import neg

from carry_return_linear import first_nonzero
from level_history import Check
from local_history import Predictor, Work
from local_history_words import Progression, Words


def gate(tape, j):
    if tape[j]:
        tape[j+1], tape[j+2] = tape[j+2], tape[j+1]


def sweep(tape, b):
    """Window at j just before gate j. Finish the last b-3 gates as well."""
    row = list(tape)
    observed = set()
    for j in range(len(row)-2):
        if j+b <= len(row):
            observed.add((j, tuple(row[j:j+b])))
        gate(row, j)
    return observed, tuple(row)


def tail(pattern):
    row = list(pattern)
    for j in range(len(row)-2):
        gate(row, j)
    return tuple(row)


class Verify(Check):
    """Find the first disagreement, with unstored binary indicators implicitly zero."""

    def __init__(self, words, n, b):
        super().__init__(words)
        self.b = b
        self.last = 2*n-b

    def agree(self, first, offers, ticks):
        w, b, last = self.w, self.b, self.last
        actual = {key for key, x in offers.items() if w.at(x, 0)}
        if actual != first:
            return 0
        if ticks == 1:
            return 1

        horizontal, vertical = {}, {}
        for (j, pat), x in offers.items():
            if j:
                horizontal.setdefault((j, pat[:-1]), []).append(x)
            if j < last:
                moved = list(pat)
                gate(moved, 0)
                horizontal.setdefault((j+1, tuple(moved[1:])), []).append(self.image(x, neg))

            # Compare length b-2 tape windows. Input bits from offset 2 on
            # haven't moved yet. After the internal sweep all but the last
            # bit have finalized. The two boundary windows cover the ends.
            before = w.slice(x, 1, ticks)
            for i in range(0 if not j else 2, 3):
                vertical.setdefault((j+i, pat[i:i+b-2]), []).append(before)
            out = tail(pat)
            after = self.image(w.slice(x, 0, ticks-1), neg)
            for i in range(3 if j == last else 1):
                vertical.setdefault((j+i, out[i:i+b-2]), []).append(after)

        good = ticks
        for equations, delay in ((horizontal, 0), (vertical, 1)):
            for row in equations.values():
                good = min(good, first_nonzero(w, row) + delay)
                if good == 1:
                    return good
        return good

    def after(self, offers, index):
        """Reconstruct the successor tape of the last verified tick."""
        bits = [None] * self.last
        end = ()
        for (j, pat), x in offers.items():
            if self.w.at(x, index):
                if j == self.last:
                    end = tail(pat)
                else:
                    bits[j] = pat[0]
        return tuple(bits) + end


def repeated(w, ticks, bit):
    x, piece = 0, w.letter(bit)
    while ticks:
        if ticks & 1:
            x = w.join(x, piece)
        ticks >>= 1
        piece = w.join(piece, piece)
    return x


class SparseClocks:
    """Discover histories with implicit zeros given frame, verify and return_keys."""

    def reset(self):
        self.work = Work()
        self.words = Words()
        self.histories = {}

    def put(self, first, ticks):
        for key in first.keys()-self.histories.keys():
            h = self.histories[key] = Predictor(self.words)
            if ticks:
                # Every factor in the all-zero prefix has a copy ending here.
                h.anchor = [ticks-1]
                h.base = ticks
                h.data = repeated(self.words, ticks, 0)
        for key, h in self.histories.items():
            h.put(first.get(key, 0))
        self.work.literals += 1

    def advance(self, tape, ticks, horizon):
        w, hs, work = self.words, self.histories, self.work
        while ticks < horizon:
            first, successor = self.frame(tape)
            work.rounds += 1
            trials = {key: h.propose() for key, h in hs.items()}
            if trials and all(trials.values()):
                length = min(horizon-ticks, min(c.length for c in trials.values()))
                offers = {key: w.slice(hs[key].data, c.start, c.start+length)
                          for key, c in trials.items()}
                good = self.verify.agree(first, offers, length)
                if good:
                    for key, h in hs.items():
                        h.copy(trials[key].start, good)
                    work.copied += good
                    work.longest = max(work.longest, good)
                    ticks += good
                    tape = self.verify.after(offers, good-1)
                    if good == length:
                        continue
                    first, successor = self.frame(tape)
                work.conflicts += 1
            self.put(first, ticks)
            tape = successor
            ticks += 1
        return tape

    def period(self, half):
        w = self.words
        matches = Progression(1, half)
        for key in self.return_keys():
            x = self.histories[key].data
            matches = matches.intersect(w.near(w.slice(x, 0, half), x, 1, half))
            if matches is None:
                return None
        return matches.first

    def discover(self, tape):
        ticks, half = 0, 1
        while True:
            tape = self.advance(tape, ticks, 2*half)
            p = self.period(half)
            if p is not None:
                return p
            ticks, half = 2*half, 2*half


class BinaryClocks(SparseClocks):
    """For binary histories each frame lists only keys whose bit is one."""

    def put(self, first, ticks):
        super().put(dict.fromkeys(first, 1), ticks)


class Patterns(BinaryClocks):
    def frame(self, tape):
        return sweep(tape, self.b)

    def return_keys(self):
        return self.initial

    def packed(self, n, b=3):
        if type(n) is not int or n < 1:
            raise ValueError('positive width required')
        self.reset()
        if n == 1:
            return dict(period=1, epsilon=0, pulses=1)
        if type(b) is not int or not 3 <= b <= 2*n:
            raise ValueError('use a window between three and the tape length')
        self.b = b
        tape = (1,)*n + (0,)*n
        self.initial, _ = sweep(tape, b)
        self.verify = Verify(self.words, n, b)
        p = self.discover(tape)
        # Terminal occupancy is the penultimate input bit. When b=3 it
        # belongs to the penultimate window's untouched suffix.
        j = min(2*n-b, 2*n-4)
        epsilon = 0
        if p % 2 == 0:
            for (i, pat), h in self.histories.items():
                if i == j and self.words.at(h.data, p//2):
                    epsilon = pat[2*n-2-j]
                    break
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)

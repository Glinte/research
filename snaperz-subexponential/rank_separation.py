"""An exact packed counter using only adjacent particle positions as histories."""

from level_history import Clocks, Frame
from rank_alignment import Separation
from rank_history import sweep


def records(row, after):
    return {i: (row[i:i+2], after[i:i+2]) for i in range(len(row)-1)}


def discontinuity(a, b):
    if a[1] != b[0]:
        return 1


def blocked(rec):
    (_, y), (a, b) = rec
    return (y, b), a == y == b


def split(rec):
    (y, z), (b, _) = rec
    return (y, b), y == b and z > y


class Verify(Separation):
    """Check proposed copies of already verified transitions of each pair."""

    def __init__(self, words):
        super().__init__(words)
        self.scale = 1

    def horizon(self, size, offers):
        return min(self.w.size[offers[i]] for i in range(size-1))

    def compatible(self, pairs, length):
        """Refine a failed certificate in time order until exact."""
        w = self.w
        pending = [(0, length, False)]
        while pending:
            start, end, retry = pending.pop()
            if retry:
                # The rejection was on genuine data. Increase the scale
                # only if the children did not already do so.
                self.scale = max(self.scale, 2*retry)
                continue
            if all(self.certify(w.slice(a, start, end), w.slice(b, start, end),
                                self.scale) for a, b in pairs):
                continue
            if end-start == 1:
                return False
            mid = (start+end)//2
            pending.extend(((start, end, self.scale), (mid, end, False),
                            (start, mid, False)))
        return True

    def prefix(self, first, offers, ticks):
        if ticks < 1:
            raise ValueError("positive duration required")
        w = self.w
        row, pairs = [0], []
        prev = None
        for i in range(len(first)):
            word = offers.get(i, 0)
            if w.size[word] < ticks or w.at(word, 0) != first[i]:
                return None
            x = w.slice(word, 0, ticks)
            if self.image(x, discontinuity, True):
                return None
            if prev is not None:
                pairs.append((self.image(prev, blocked), self.image(x, split)))
            row.append(w.at(x, ticks-1)[1][1])
            prev = x
        if not self.compatible(pairs, ticks):
            return None
        return Frame(tuple(row), dict.fromkeys(first, ticks))


class AlignedRanks(Clocks):
    def checker(self, words):
        self.verify = Verify(words)
        return self.verify

    def step(self, row):
        after, _ = sweep(row)
        return after, records(row, after)

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        p = self.discover((0,)*n)
        epsilon = 0
        if p % 2 == 0:
            last = self.histories[n-2].data
            epsilon = int(self.words.at(last, p//2-1)[1][1] == n-1)
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)

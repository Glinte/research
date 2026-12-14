"""An exact counter from two gap observations of the same gate."""

from level_history import Clocks, Frame
from rank_cover import step
from rank_separation import Verify as Aligned


def records(before, after):
    """Use a fixed exterior particle at n+1 to keep the last gap >=2."""
    n = len(before)
    behind = before[1:]+(n+1,)
    ahead = after[1:]+(n+1,)
    z = [q-x for q, x in zip(behind, before)]
    a = [q-x for q, x in zip(behind, after)]
    out = {}
    for i in range(n-1):
        out[i, 0] = ahead[i]-after[i], z[i+1]
        out[i, 1] = a[i], a[i+1]
    return out


def guarded(before, after):
    """Append one bit to each reflected word about two consecutive outputs."""
    out = records(before, after)
    for i in range(len(before)-1):
        guard = before[i+1]-before[i] == 1 or out[i, 0][0] == 1
        out[i, 1] += (guard,)
    return out


def left(pair):
    return pair[0]


def right(pair):
    return pair[1]


def ordinary(pair):
    return ((0, 0) if pair == (1, 1) else pair), pair == (1, 1)


def reflected(pair):
    x, y = pair
    if x >= 2:
        return pair, False
    if pair == (0, 0) or pair == (1, 1):
        return (0, 0), x == 1
    return ((0, y-1) if x else (1, y+1)), False


def ordinary_key(pair):
    return ordinary(pair)[0]


def reflected_key(letter):
    return reflected(letter[:2])[0]


def consecutive(x, y):
    return x[0] == 1 or y[0] == 1


def guard(letter):
    return letter[2]


def violation(x, y):
    if x[:2] == (1, 1) and guard(y):
        return 1


class Verify(Aligned):
    """The proposals are copies, so each local letter is individually legal."""

    def horizon(self, size, offers):
        return min(self.w.size[offers[i, d]] for i in range(size-1) for d in (0, 1))

    def gates(self, pairs, ticks):
        joins = [(self.image(x, ordinary), self.image(y, reflected)) for x, y in pairs]
        return self.compatible(joins, ticks)

    def prefix(self, first, offers, ticks):
        if ticks < 1:
            raise ValueError("positive duration required")
        w = self.w
        streams = {}
        for key, letter in first.items():
            x = offers.get(key, 0)
            if w.size[x] < ticks or w.at(x, 0) != letter:
                return None
            streams[key] = w.slice(x, 0, ticks)
        gates = len(first)//2
        joins = []
        row = [0]
        for i in range(gates):
            x, y = streams[i, 0], streams[i, 1]
            new = self.image(x, left)
            old = self.image(y, left)
            if i:
                if not w.equal(old, self.image(streams[i-1, 1], right)):
                    return None
                old = self.image(streams[i-1, 0], right)
            if not w.equal(w.slice(old, 1, ticks), w.slice(new, 0, ticks-1)):
                return None
            if i+1 == gates:
                old, last = self.image(x, right), self.image(y, right)
                if not w.equal(w.slice(old, 1, ticks), w.slice(last, 0, ticks-1)):
                    return None
            joins.append((x, y))
            row.append(row[-1]+w.at(new, ticks-1))
        if not self.gates(joins, ticks):
            return None
        return Frame(tuple(row), dict.fromkeys(first, ticks))


class GuardCheck(Verify):
    def gates(self, pairs, ticks):
        w = self.w
        for x, y in pairs:
            if not w.equal(self.image(x, ordinary_key), self.image(y, reflected_key)):
                return False
            # The first bit was checked literally. A left move with a
            # tied follower leaves that follower tied on the next input.
            if not w.equal(self.image(x, consecutive, True), w.slice(self.image(y, guard), 1, ticks)):
                return False
            if self.image(y, violation, True):
                return False
            if w.at(x, ticks-1) == (1, 1) and w.at(y, ticks-1)[:2] == (1, 1):
                return False
        return True


class GapPairs(Clocks):
    verifier = Verify
    encode = staticmethod(records)

    def checker(self, words):
        self.verify = self.verifier(words)
        return self.verify

    def step(self, row):
        after = step(row)
        return after, self.encode(row, after)

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        period = self.discover((0,)*n)
        epsilon = 0
        if not period % 2:
            last = self.histories[n-2, 1].data
            epsilon = int(self.words.at(last, period//2-1)[1] == 2)
        return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-n+1)


class Guarded(GapPairs):
    """Use only projections and equality, with no alignment search."""

    verifier = GuardCheck
    encode = staticmethod(guarded)

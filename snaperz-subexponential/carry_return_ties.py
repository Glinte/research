"""Count from individual particle gaps and their zero-gap parity. See carry-return-ties.md."""

from operator import neg

from carry_return_linear import first_nonzero
from carry_return_patterns import SparseClocks, repeated
from level_history import Check


def twice(x):
    return 2*x


def zero(x):
    return int(x == 0)


def bias(x):
    return -2*x + 2*(x == 1) - (x == 0)


def last(x):
    return -(1-x if x < 2 else x)


def frame(gaps):
    """Keep the new gaps A, intermediate gaps C, and parity bits R separately."""
    c = gaps[0]
    result, values = {}, []
    for i, b in enumerate(gaps[1:]):
        if bool(c) != bool(b):
            result['R', i] = 1
        a = c - (c == 1) + (c == 0 and b > 0)
        values.append(a)
        if a:
            result['A', i] = a
        c += b-a
        if c:
            result['C', i+1] = c
    a = -last(c)
    values.append(a)
    if a:
        result['A', len(gaps)-1] = a
    return result, tuple(values)


class Verify(Check):
    def __init__(self, words, n):
        super().__init__(words)
        self.width = n-1

    def agree(self, first, offers, ticks):
        w, size = self.w, self.width
        if {key: w.at(x, 0) for key, x in offers.items() if w.at(x, 0)} != first:
            return 0
        if ticks == 1:
            return 1
        blank = repeated(w, ticks-1, 0)
        post = {key: w.slice(x, 1, ticks) for key, x in offers.items()}
        prior = {i: w.slice(x, 0, ticks-1) for (kind, i), x in offers.items() if kind == 'A'}
        c = prior.get(0, blank)
        good = ticks
        for i in range(size-1):
            a = post.get(('A', i), blank)
            b = prior.get(i+1, blank)
            r = post.get(('R', i), blank)
            after = post.get(('C', i+1), blank)
            laws = ((self.image(a, twice), self.image(c, bias), self.image(b, zero), self.image(r, neg)),
                    (a, after, self.image(c, neg), self.image(b, neg)))
            for terms in laws:
                good = min(good, 1 + first_nonzero(w, terms))
                if good == 1:
                    return good
            c = after
        end = post.get(('A', size-1), blank)
        return min(good, 1 + first_nonzero(w, (end, self.image(c, last))))

    def after(self, offers, index):
        result = [0]*self.width
        for (kind, i), x in offers.items():
            if kind == 'A':
                result[i] = self.w.at(x, index)
        return tuple(result)


class Ties(SparseClocks):
    frame = staticmethod(frame)

    def return_keys(self):
        return (key for key in self.histories if key[0] == 'A')

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError('positive width required')
        self.reset()
        if n == 1:
            return dict(period=1, epsilon=0, pulses=1)
        self.verify = Verify(self.words, n)
        p = self.discover((0,)*(n-1))
        epsilon = 0
        if p % 2 == 0:
            position = sum(self.words.at(self.histories[key].data, p//2-1)
                           for key in self.return_keys())
            epsilon = int(position == n-1)
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)

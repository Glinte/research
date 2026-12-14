"""Two binary prefix-parity histories per Fredkin gate. See carry-return-patterns.md."""

from operator import neg

from carry_return_linear import first_nonzero
from carry_return_patterns import BinaryClocks, repeated
from level_history import Check


def twice(bit):
    return 2*bit


def frame(u):
    """Use i for the new prefix parity V_i and ~i for the auxiliary bit R_i."""
    v = [u[0]]
    ones = set()
    for i in range(len(u)-2):
        previous = v[i-1] if i else 0
        r = previous ^ v[i] ^ u[i+2]
        if r:
            ones.add(~i)
        flip = (previous ^ v[i]) & (v[i] ^ u[i+2])
        v.append(u[i+1] ^ flip)
        if v[-1]:
            ones.add(i+1)
    v.append(u[-1])
    return ones, tuple(v)


class Verify(Check):
    def __init__(self, words, n):
        super().__init__(words)
        self.n = n

    def agree(self, first, offers, ticks):
        w, n = self.w, self.n
        if {key for key, x in offers.items() if w.at(x, 0)} != first:
            return 0
        if ticks == 1:
            return 1
        # Missing keys are all-zero histories. Word 0 omits the term.
        one = repeated(w, ticks, 1)
        data = {**offers, 0: one, 2*n-1: one if n % 2 else 0}
        v = {key: w.slice(x, 1, ticks) for key, x in data.items() if x}
        u = {key: w.slice(x, 0, ticks-1) for key, x in data.items() if x and key >= 0}
        good = ticks
        for i in range(2*n-2):
            terms = [self.image(v.get(i+1, 0), twice),
                     self.image(u.get(i+1, 0), twice), v.get(i, 0),
                     self.image(v.get(i-1, 0), neg) if i else 0,
                     self.image(u.get(i+2, 0), neg), v.get(~i, 0)]
            terms = list(filter(None, terms))
            if terms:
                good = min(good, 1 + first_nonzero(w, terms, modulus=4))
                if good == 1:
                    break
        return good

    def after(self, offers, index):
        row = [0]*(2*self.n)
        row[0], row[-1] = 1, self.n % 2
        for j, x in offers.items():
            if j > 0:
                row[j] = self.w.at(x, index)
        return tuple(row)


class Parity(BinaryClocks):
    frame = staticmethod(frame)

    def return_keys(self):
        return (j for j in self.histories if j > 0)

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError('positive width required')
        self.reset()
        if n == 1:
            return dict(period=1, epsilon=0, pulses=1)
        self.verify = Verify(self.words, n)
        initial = tuple(min(i+1, n) % 2 for i in range(2*n))
        p = self.discover(initial)
        epsilon = 0
        if p % 2 == 0:
            for i in (2*n-3, 2*n-2):
                if i in self.histories:
                    epsilon ^= self.words.at(self.histories[i].data, p//2-1)
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)

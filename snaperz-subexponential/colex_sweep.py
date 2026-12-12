"""One increment and a cubic grammar of signed integer jumps.

All coordinates here are occupancy words, numbered by cyclic colex order.
See colex-sweep.md.
"""

from itertools import accumulate
from math import comb


def ballot(j, t):
    """Number of legal prefixes of length j+1 and total mass t>=j+1."""
    return comb(j+t, j)-(comb(j+t, j-1) if j else 0)


def rank(x):
    """Zero-based cyclic colex rank."""
    s = list(accumulate(x, initial=0))
    n = len(x)
    if not n or s[-1] != n or any(v < 0 or s[j] < j for j, v in enumerate(x)):
        raise ValueError('bad Catalan word')
    return sum(ballot(j-1, j)+ballot(j, s[j+1])-ballot(j, s[j])
               for j in range(1, n) if s[j] > j)


def state(n, index):
    if n < 1 or not 0 <= index < ballot(n-1, n):
        raise ValueError('bad rank')
    x = [0]*n
    t = n
    for j in range(n-1, 0, -1):
        for s in (j, *range(t, j, -1)):
            size = ballot(j-1, s)
            if index < size:
                x[j] = t-s
                t = s
                break
            index -= size
    x[0] = t
    return tuple(x)


def increment(x):
    """Stop the ordinary sweep at its first output greater than one."""
    y = list(x)
    for j in range(len(x)-1):
        if y[j] == 1:
            y[j], y[j+1] = y[j+1]+1, 0
            break
        y[j] -= 1
        y[j+1] += 1
        if y[j] > 1:
            break
    return tuple(y)


class Grammar:
    """Constant runs and concatenations, with random access by position."""

    def __init__(self):
        self.rules = [(0, 0, 0)]
        self._index = {}

    def _add(self, rule):
        if rule not in self._index:
            self._index[rule] = len(self.rules)
            self.rules.append(rule)
        return self._index[rule]

    def _run(self, size, jump=0):
        return self._add((size, 0, jump)) if size else 0

    def _join(self, *parts):
        left = 0
        for right in parts:
            if right:
                if left:
                    size = self.rules[left][0]+self.rules[right][0]
                    left = self._add((size, left, right))
                else:
                    left = right
        return left

    def _read(self, z, index):
        while True:
            _, left, right = self.rules[z]
            if not left:
                return right
            size = self.rules[left][0]
            if index < size:
                z = left
            else:
                index -= size
                z = right


class Jumps(Grammar):
    """Straight-line grammar of all rank corrections with run leaves."""

    def __init__(self, n):
        if n < 1:
            raise ValueError('positive width required')
        self.n = n
        self.sizes = [[ballot(j, t) if t > j else 0 for t in range(n+1)]
                      for j in range(n+1)]
        self.size = self.sizes[n-1][n]
        super().__init__()
        self.layers = [0]+[self._layer(i) for i in range(1, n)]
        del self._index

    def _layer(self, i):
        n = self.n
        b = self.sizes
        words = {}

        def old(k, s, r):
            return words[k, s, r if s <= i+1 else 0]

        for k in range(1, n+1):
            high = 0
            for r in range(max(k, i), n+1):
                if k > 1 and r > i+1:
                    high = self._join(old(k-1, r, r), high)
                for t in (range(r, n+1) if r <= i+1 else (0,)):
                    if k == 1:
                        words[k, r, t] = self._run(1)
                        continue
                    d0 = d1 = 0
                    if k <= i and r <= i+1 and t > i:
                        if k == i:
                            d0 = b[i-1][i]+b[i][t]-b[i][i+1]
                        else:
                            d0, d1 = -b[k-1][i+1], -b[k-1][i]
                        if r == i+1:
                            d0, d1 = -d0, -d1
                    # s=k-1 first, then r,r-1,...,k. Descend if s>=i.
                    first = (old(k-1, k-1, r) if k-1 >= i else
                             self._join(self._run(1), self._run(b[k-2][k-1]-1, d0)))
                    last = b[k-1][i-1]-b[k-2][k-1] if k < i else 0
                    z = self._join(first, high,
                                   old(k-1, i+1, r) if k <= i+1 <= r else 0,
                                   old(k-1, i, r) if k <= i else 0,
                                   self._run(last, d1))
                    assert self.rules[z][0] == b[k-1][r]
                    words[k, r, t] = z
        return old(n, n, n)

    def jump(self, i, index):
        """Read a single signed displacement in the current layer."""
        if not (1 <= i < self.n and 0 <= index < self.size):
            raise ValueError('bad layer or position')
        return self._read(self.layers[i], index)

    def successor(self, index):
        index = (index+1) % self.size
        for i in range(3, self.n):
            index += self.jump(i, index)
        return index

    def count(self):
        """Count a lap from rank zero, using only additions and grammar lookups."""
        period = visits = index = 0
        while True:
            visits += self.n > 1 and index < self.sizes[self.n-2][self.n-1]
            index = self.successor(index)
            period += 1
            if not index:
                epsilon = visits % 2
                return {'period': period, 'epsilon': epsilon,
                        'pulses': (1+epsilon)*period-self.n+1}

"""Count a lap with separated runs of colex corrections.

Positions are indexed from zero here, so gate i moves p[i]. The final
virtual position is always n. See colex-carries.md.
"""

from bisect import bisect_left
from collections import Counter
from functools import lru_cache


def _scan(p, gates, first):
    """Apply the selected corrections after a carry ending at first+1."""
    for i in gates:
        a = p[i-1]
        if a > first and p[i+1] > a and p[i] <= a+1:
            p[i] = 2*a+1-p[i]


def _components(gates):
    used = sorted(set(gates))
    while used:
        k = 1
        while k < len(used) and used[k] == used[k-1]+1:
            k += 1
        a, b = used[0], used[k-1]
        yield a, b, tuple(i-a+1 for i in gates if a <= i <= b)
        used = used[k:]


class Carries:
    """Canonical counter for a word of corrections repeated after each increment."""

    def __init__(self, n, gates):
        if type(n) is not int or n < 1:
            raise ValueError('bad width')
        self.n = n
        gates = tuple(gates)
        if any(not 1 <= i < n for i in gates):
            raise ValueError('bad gate')
        self.gates = tuple(i for i in gates if i >= 3)
        self.components = tuple(_components(self.gates))
        active = set(self.gates)
        self.fixed = tuple(i for i in range(n+1) if i not in active)

    def count(self):
        """Return period and number of terminal visits from the all-singleton state."""
        n = self.n
        self.calls = Counter()
        self.steps = Counter()

        @lru_cache(None)
        def double(j, bit, word):
            # A local time of 2**bit ticks. Include boundaries in the key.
            _, right, gates = self.components[j]
            if not bit:
                z = list(word)
                _scan(z, gates, -1)
                return tuple(z), int(right == n-1 and word[-2] == n-1)
            w, x = double(j, bit-1, word)
            z, y = double(j, bit-1, w)
            return z, x+y

        def advance(length, p):
            if length == 1:
                return p, 0, 0
            # The first particle beyond the first length sites which
            # is fixed by all corrections. The sentinel always qualifies.
            cut = self.fixed[bisect_left(self.fixed, bisect_left(p, length))]
            head, dt, visits = run(length, p[:cut+1])
            if cut >= n-1:
                return head+p[cut+1:], dt, visits
            z = list(head+p[cut+1:])
            visits = dt*(p[-2] == n-1)
            for j, (a, b, _) in enumerate(self.components):
                if a <= cut:
                    continue
                word = p[a-1:b+2]
                total = 0
                bits = dt
                while bits:
                    low = bits & -bits
                    word, v = double(j, low.bit_length()-1, word)
                    total += v
                    bits -= low
                z[a-1:b+2] = word
                if b == n-1:
                    visits = total
            return tuple(z), dt, visits

        @lru_cache(None)
        def run(length, prefix):
            """From length-1 reset digits to just before a carry into length."""
            self.calls[length] += 1
            # An arbitrary completion suffices for the prefix result.
            size = len(prefix)
            p = prefix+tuple(range(size, n+1))
            k = length-1
            ticks = visits = 0
            while True:
                self.steps[length] += 1
                p, dt, dv = advance(k, p)
                ticks += dt
                visits += dv
                s = bisect_left(p, k)
                if s == k+1:
                    return p[:size], ticks, visits
                t = bisect_left(p, k+1)
                u = t if s == k else s-1
                ticks += 1
                visits += p[-2] == n-1
                z = list(range(k-1))+[k-1]*(u-k+1)+[k]*(t-u)+list(p[t:])
                _scan(z, self.gates, k-1)
                p = tuple(z)

        p, ticks, visits = advance(n, tuple(range(n+1)))
        self.doublings = double.cache_info().currsize
        run.cache_clear()
        double.cache_clear()
        return ticks+1, visits+(p[-2] == n-1)

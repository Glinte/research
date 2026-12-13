"""Sparse midpoint candidates from the two terminal ends of each erasure gap.

The three smaller-width queries in Queries are charged literal references.
See carry-return-centers.md for the factorization and remaining costs.
"""

from collections import Counter

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from reflection_bridge import contact_reflection_diagonal
from snaperz import sweep


class Queries:
    def __init__(self):
        self.work = Counter()

    def _step(self, x, kind, backward=False):
        self.work[kind] += 1
        self.work['gates'] += max(0, len(x)-1)
        return (inverse_sweep if backward else sweep)(x)

    def _reflect(self, x, contact=False):
        method = contact_reflection_diagonal if contact else retiming_word
        self.work['reflections'] += 1
        self.work['gates'] += max(0, len(x)-1)**2
        return method(x)

    def first(self, x):
        """First positive terminal time and endpoint on a nonsilent orbit."""
        self.work['first_queries'] += 1
        y, t = x, 0
        while True:
            y = self._step(y, 'first_sweeps')
            t += 1
            if y[-1]:
                return t, y
            if y == x:
                raise ValueError('silent prefix')

    def previous(self, x, cap):
        """First nonnegative inverse terminal time and endpoint through cap."""
        self.work['previous_queries'] += 1
        for t in range(cap+1):
            if x[-1]:
                return t, x
            if t < cap:
                x = self._step(x, 'previous_sweeps', True)
        return None

    def power(self, x, count):
        """Nonnegative power, skipping cycles only after an exact return."""
        if count == 0 or len(x) <= 1:
            return x
        self.work['power_queries'] += 1
        self.work['power_ticks'] += count
        y = x
        for t in range(1, count+1):
            y = self._step(y, 'power_sweeps')
            if y == x:
                count %= t
                break
        else:
            return y
        for _ in range(count):
            y = self._step(y, 'power_sweeps')
        return y

    def gap(self, u):
        """One prefix stage. Return its length, terminal endpoint and candidate."""
        length, end = self.first(u)
        old = self.previous(u, length-1)
        if old is not None and self._reflect(end, contact=True) == old[1]:
            self.work['prefix_candidates'] += 1
            return length, end, length-1-old[0]
        return length, end, None

    def _short(self, x, count):
        for _ in range(abs(count)):
            x = self._step(x, 'short_sweeps', count < 0)
        return x

    def _bridge(self, x, r, length):
        """Check candidate offsets 2r,...,2r+length-1 by a short scan."""
        target, y = self._reflect(x), x
        for d in range(length):
            if y == target:
                period = 2*r + d + len(x) - 1
                bit = 0
                if period % 2 == 0:
                    bit = self._short(x, (d-len(x)+1)//2)[-1]
                return _answer(len(x), period, bit)
            if d+1 < length:
                y = self._step(y, 'short_sweeps')
        return None

    def _suffix(self, u, v, r, delta):
        """Check D A^delta v=v at half time. Keep that power if it fails."""
        half, parity = divmod(delta, 2)
        y = self.power(v, half)
        if self._short(y, parity) != self._reflect(y):
            return None, half, y
        n = len(u) + len(v)
        period = 2*r + len(u) + delta + n - 1
        bit = 0
        if period % 2 == 0:
            offset = (delta-len(v)+1)//2
            if offset < 0:
                bit = self._short(u+v, offset)[-1]
            else:
                bit = self._short(y, offset-half)[-1]
        return _answer(n, period, bit), half, y

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError('positive width required')
        if n == 1:
            return _answer(n, 1, 0)
        x, r = (1,)*n, 0
        while True:
            self.work['markers'] += 1
            k = _proper_cut(x)
            wait = 0 if k else x[0]-1
            y = self._short(x, wait)
            k = k or _proper_cut(y)
            answer = self._bridge(x, r, 2*wait+k)
            if answer is not None:
                return answer
            r += wait
            u, v = y[:k], y[k:]
            while u:
                length, end, delta = self.gap(u)
                used, current = 0, v
                if delta is not None:
                    answer, used, current = self._suffix(u, v, r, delta)
                    if answer is not None:
                        return answer
                current = self.power(current, length-1-used)
                u, v = end[:-1], self._step((1,)+current, 'arrivals')
                r += length
            x = v


def _proper_cut(x):
    total = cut = 0
    for j, a in enumerate(x[:-1], 1):
        total += a
        if total == j:
            cut = j
    return cut


def _answer(n, period, bit):
    return dict(period=period, epsilon=bit, pulses=(1+bit)*period-n+1)

"""Enumerate the positive ordered-rise packets using two forward traversals."""

from typing import NamedTuple

from rank_cover import step
from rank_release_images import Descending


def back(x):
    """Inverse rank sweep."""
    y = list(x)
    for i in range(len(x)-1, 0, -1):
        gap = y[i]-y[i-1]
        if gap == 1:
            y[i] -= 1
        elif gap == 0 and (i+1 == len(x) or y[i+1] > y[i]):
            y[i] += 1
    return tuple(y)


def reflect(x, rank):
    """Read particle j after rank-j signed sweeps, with ranks starting at one."""
    y = list(x)
    z = x
    for i in range(rank-2, -1, -1):
        z = step(z)
        y[i] = z[i]
    z = x
    for i in range(rank, len(x)):
        z = back(z)
        y[i] = z[i]
    return tuple(y)


class Packet(NamedTuple):
    key: int
    duration: int
    parity: int
    origin: tuple
    endpoint: tuple


class Dual(Descending):
    """Use recursion for first contacts, including under packed reflection."""

    def __init__(self, margin=2):
        super().__init__(margin, rises=True)

    def _wait(self, x, cut):
        """One strictly later contact. All starts here are packed phases."""
        span = self._single(x)
        if span.end[cut]-span.end[cut-1] <= 1:
            return span
        run = self._split(x, cut, 4**len(x), None)
        while True:
            try:
                next(run)
                self.work.units += 1
            except StopIteration as done:
                return done.value

    def _traverse(self, x, *, ascending):
        """Weak ascending contacts or strict descending rises."""
        n = len(x)
        ticks = parity = 0
        for i in (range(2, n) if ascending else range(n-1, 0, -1)):
            if ascending and x[i]-x[i-1] <= 1:
                continue
            span = self._wait(x, i)
            ticks += span.ticks
            parity ^= span.parity >> (n-1) & 1
            x = span.end
            assert x[i]-x[i-1] <= 1
        if not ascending:
            while x[1] == 0:
                ticks += 1
                parity ^= x[-1] == n-1
                x = step(x)
        return ticks, parity, x

    def generate(self, n):
        """Output each rise-image packet once in increasing unwrapped phase."""
        if type(n) is not int or n < 2:
            raise ValueError("need at least two particles")
        x = start = tuple(range(n))
        s = n-1
        while True:
            # Reverse from phase s through previous rises by reflected contacts.
            reflected = reflect(x, 1)
            v = reflected
            initial = 0
            for _ in range(n-2):
                v = back(v)
                initial ^= v[-1] == n-1
            d, left, y = self._traverse(reflected, ascending=True)
            t = s-(d+n-2)
            origin = reflect(y, n-1)
            # Forward from t to the next distinct image of the ordered map.
            e, right, x = self._traverse(origin, ascending=False)
            assert t+e > s
            yield Packet(t, t+e-s, initial ^ left ^ right, origin, x)
            s = t+e
            if x == start:
                break

    def packed(self, n):
        if n == 1 and type(n) is int:
            return dict(period=1, epsilon=0, pulses=1, packets=0)
        ticks = epsilon = count = 0
        for packet in self.generate(n):
            ticks += packet.duration
            epsilon ^= packet.parity
            count += 1
        return dict(period=ticks, epsilon=epsilon,
                    pulses=(1+epsilon)*ticks-n+1, packets=count)

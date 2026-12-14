"""Local two-color certificates for clocks on arbitrary particle gaps.

A sweep on N=n-1 letters ends in a free toggle of the final 0 or 1.
Values use a register scaled by u**(-sum(gaps)). See gap-clock.md.
"""

from dataclasses import dataclass
from math import gcd

from facilitated_sweep import scheduled, toggle


def _rem(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length()-b.bit_length())
    return a


def _irreducible(k):
    for p in range((1 << k)+1, 2 << k, 2):
        if all(_rem(p, d) for d in range(2, 1 << (1+k//2))):
            return p
    raise AssertionError("no irreducible polynomial")


class Weights:
    """Z/m, or the binary field of size q, with a distinguished unit u."""

    def __init__(self, q, u=1, *, binary=False):
        if type(q) is not int or q < 2 or type(u) is not int or not 1 <= u < q:
            raise ValueError('bad coefficient parameters')
        self.q, self.u = q, u
        if binary:
            if q & (q-1):
                raise ValueError('binary field size must be a power of two')
            self.poly = _irreducible(q.bit_length()-1)
        else:
            if gcd(q, u) != 1:
                raise ValueError('the position weight must be a unit')
            self.poly = 0
        order = [1]
        a = u
        while a != 1:
            order.append(a)
            a = self.mul(a, u)
        self.powers = tuple(order)

    def add(self, a, b):
        return a ^ b if self.poly else (a+b) % self.q

    def sub(self, a, b):
        return a ^ b if self.poly else (a-b) % self.q

    def mul(self, a, b):
        if not self.poly:
            return a*b % self.q
        value = 0
        while b:
            if b & 1:
                value ^= a
            b >>= 1
            a <<= 1
            if a >= self.q:
                a ^= self.poly
        return value

    def power(self, exponent):
        return self.powers[exponent % len(self.powers)]

    def shift(self, a, exponent):
        return self.mul(a, self.power(exponent))


def advance(z):
    """The ordinary scan on the unbounded alphabet, without the sentinel."""
    y = list(z)
    for i in range(len(y)-1):
        toggle(y, i)
    if y and y[-1] < 2:
        y[-1] ^= 1
    return tuple(y)


def wall(a):
    return 1-a if a < 2 else a


DEAD = (0, 0)


def edge(t, a, s):
    return t[a][s-1] if s and a < len(t) else DEAD


def follow(w, first, a, second, b, s):
    p, e = edge(first, a, s)
    r, f = edge(second, b, p)
    return (r, w.add(w.shift(e, -b), f)) if r else DEAD


@dataclass(frozen=True)
class Layer:
    """The last period columns repeat forever. Zero period rejects larger gaps."""
    X: tuple
    Y: tuple
    period: int = 0

    def index(self, a):
        if self.period and a >= len(self.X):
            return len(self.X) - self.period + (a - len(self.X)) % self.period
        return a


@dataclass(frozen=True)
class Clock:
    weights: Weights
    layers: tuple

    def value(self, z):
        """Return the unscaled clock or None on rejection."""
        if len(z) != len(self.layers) or any(type(a) is not int or a < 0 for a in z):
            raise ValueError('wrong gap vector')
        w = self.weights
        s, r = 1, 0
        for layer, a in zip(self.layers, z):
            s, add = edge(layer.Y, layer.index(a), s)
            if not s:
                return None
            r = w.add(w.shift(r, -a), add)
        return w.shift(r, sum(z))

    def verify(self):
        """Check local identities on the entire alphabet. Return the defect."""
        if not self.layers:
            raise ValueError('use the direct count at n=1')
        w = self.weights
        for site in self.layers:
            if len(site.X) != len(site.Y) or len(site.X) < 2:
                raise ValueError('invalid alphabet')
            if (type(site.period) is not int or not 0 <= site.period <= len(site.X)-2
                    or site.period % len(w.powers)):
                raise ValueError('invalid high-letter period')
        size = 1
        for i, site in enumerate(self.layers):
            x, y = site.X, site.Y
            if not i and x != y:
                raise ValueError('left boundary')
            last = i+1 == len(self.layers)
            high = 0
            for t in (x, y):
                for a, col in enumerate(t):
                    if len(col) != size:
                        raise ValueError('invalid source width')
                    for s, (r, f) in enumerate(col, 1):
                        if r < 0 or not 0 <= f < w.q or (not r and f):
                            raise ValueError('invalid edge')
                        if not last and (r == 1) != (s == 1 and a == 0):
                            raise ValueError('lost the all-zero flag')
                        high = max(high, r)
            if last:
                if high != 1:
                    raise ValueError('expected one accepting state')
                defect = None
                for a in range(len(x)):
                    b = wall(a)
                    for s in range(1, size+1):
                        r, f = edge(x, a, s)
                        t, g = edge(y, b, s)
                        if r != t:
                            raise ValueError('right boundary domain')
                        diff = w.sub(g, w.shift(f, a-b))
                        if s == 1 and b == 0:
                            if not t:
                                raise ValueError('root rejected')
                            defect = w.sub(1, diff)
                        elif t and diff != 1:
                            raise ValueError('right boundary increment')
                return defect
            nxt = self.layers[i+1]
            for a in range(len(x)):
                # Check both directions across a repeat or rejection boundary.
                for b in range(len(nxt.X)+1):
                    pair = [a, b]
                    toggle(pair, 0)
                    c, d = pair
                    j, k = nxt.index(b), nxt.index(d)
                    for s in range(1, size+1):
                        if follow(w, x, a, nxt.Y, j, s) != follow(w, y, c, nxt.X, k, s):
                            raise ValueError('local exchange')
            size = high


def lap_clock(n, weights):
    """Minimal register clock on the supplied width's root orbit, for tests.

    This control pays for the whole orbit. The synthesis algorithm does not
    call it. Splitting the all-zero prefix from other states is compulsory.
    """
    if n < 2:
        raise ValueError('n>=2 required')
    w = weights
    word = (0,)*(n-1)
    nodes = {}
    value = 0
    while word not in nodes:
        nodes[word] = 1, w.shift(value, -sum(word))
        word = advance(word)
        value = w.add(value, w.power(sum(word)))
    layers = []
    for i in range(n-1, 0, -1):
        parents, classes = {}, {}
        rows = []
        for u in sorted({z[:-1] for z in nodes}):
            k = next(a for a in range(i+1) if u+(a,) in nodes)
            offset = w.shift(nodes[u+(k,)][1], k)

            def dest(v, a, nodes=nodes, offset=offset):
                r, f = nodes.get(v, DEAD)
                return (r, w.sub(f, w.shift(offset, -a))) if r else DEAD

            y = tuple(dest(u+(a,), a) for a in range(i+1))
            x = tuple(dest(scheduled(u+(a,), range(i-2, -1, -1)), a)
                      for a in range(i+1))
            number = classes.setdefault((any(u), y), len(classes)+1)
            if number > len(rows):
                rows.append((x, y))
            else:
                assert rows[number-1] == (x, y)
            parents[u] = number, offset
        layers.append(Layer(*[tuple(zip(*columns)) for columns in zip(*rows)]))
        nodes = parents
    result = Clock(w, tuple(reversed(layers)))
    assert result.verify() == value
    return result

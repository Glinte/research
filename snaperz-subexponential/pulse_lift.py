"""A family of delayed corner toggles on k-Dyck paths.

The three indices of a bit are time, rank and site.  The integer s is
the time offset of the guard, with 1 <= s <= k+1.  An initial row fixes
both halves of the spacetime array, including for s=k+1.
"""

from fuss_sweep import sweep


def _check(x, k, s):
    if type(k) is not int or type(s) is not int or not 1 <= s <= k+1:
        raise ValueError("use k>=1, 1<=s<=k+1")
    if not x or any(type(a) is not int or not 0 <= a <= k*j or
                    (j and a < x[j-1]) for j, a in enumerate(x)):
        raise ValueError("a nonempty k-Dyck word is required")


class History:
    """Construct the requested time interval including the lookahead cones."""

    def __init__(self, x, k, s, low, high):
        _check(x, k, s)
        if not low <= 0 <= high:
            raise ValueError("the interval must include time zero")
        self.k, self.s, self.m = k, s, len(x)
        self.width = b = k*(self.m-1)
        self.low, self.high = low, high
        # The largest t+i+j through all requested rows. For negative
        # rows include every guard needed at a positive time as well.
        limit = high+b+self.m-2
        self.bits = bits = {}
        for j, a in enumerate(x):
            for i in range(b):
                bits[0, i, j] = i >= a
        for d in range(1, limit+1):
            # For t+i+j tied, process the smaller times first.
            for t in range(max(1, d-b-self.m+2), d+1):
                for i in range(max(0, d-t-self.m+1), min(d-t+1, b)):
                    j = d-t-i
                    bits[t, i, j] = bits[t-1, i, j] ^ self._toggle(t-1, i, j)
        for t in range(-1, low-1, -1):
            for i in reversed(range(b)):
                for j in reversed(range(self.m)):
                    bits[t, i, j] = bits[t+1, i, j] ^ self._toggle(t, i, j)

    def at(self, t, i, j):
        if j < 0:
            return True
        if j >= self.m or i < 0:
            return False
        if i >= self.width:
            return True
        return self.bits[t, i, j]

    def _toggle(self, t, i, j):
        return (not self.at(t+1, i-1, j) and self.at(t+1, i, j-1)
                and self.at(t, i+1, j) and not self.at(t, i, j+1)
                and not self.at(t+self.s, i-self.k, j-1))

    def sample(self, time):
        """Read one position vector along the supplied time surface."""
        return tuple(sum(not self.at(time(i, j), i, j) for i in range(self.width))
                     for j in range(self.m))

    def row(self, t):
        if t < self.low or t > self.high:
            raise ValueError("row outside the requested interval")
        return self.sample(lambda i, j: t)


def power(x, k, s, t):
    """Literal powers for auditing. All intermediate gates are evaluated."""
    return History(x, k, s, min(t, 0), max(t, 0)).row(t)


def dual(x, k, s):
    """Send s to k+2-s, reverse time and keep the packed root fixed."""
    h = History(x, k, s, -k*(len(x)-1), len(x)-1)
    return h.sample(lambda i, j: len(x)-1-i-j)


def diagonal(x, k):
    """Change F_k to the positive time direction of G(k,k)."""
    _check(x, k, k)
    result = list(range(len(x)))
    j = 0
    i = 0
    while True:
        while j < len(x) and x[j] <= i:
            result[j] = i
            j += 1
        if j == len(x):
            return tuple(result)
        x = sweep(x, k)
        i += 1


def paired(x, k):
    """Binary word just before the first active layer at even k."""
    if k % 2:
        raise ValueError("the self-dual case needs even k")
    h = History(x, k, k//2+1, -k*(len(x)-1), len(x))
    w = h.sample(lambda i, j: (len(x)-i-j)//2)
    return sum(1 << (a+j) for j, a in enumerate(w))


def layer(bits, m, k, parity):
    """Exchange active pairs when at least one of the previous k bits is set."""
    if k <= 0 or k % 2:
        raise ValueError("the self-dual case needs positive even k")
    control = 0
    for d in range(1, k+1):
        control |= bits << d
    mask = ((1 << (2*((k+1)*m//2)))-1)//3 << (parity % 2)
    mask &= (1 << ((k+1)*m-1))-1
    return bits ^ (3*(control & mask & (bits ^ (bits >> 1))))

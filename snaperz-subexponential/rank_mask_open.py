"""A native open strip with exact reflection and independently hidden current."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Strip:
    r: int

    @property
    def size(self):
        return 2**self.r

    @property
    def edge(self):
        return 4 * self.r

    @property
    def n(self):
        return 40 * self.r

    @property
    def theta(self):
        return 2 - 8 * self.r

    @property
    def spacing(self):
        return 64 * self.size**2

    @property
    def window(self):
        return self.size * (self.spacing - 2)

    @property
    def period(self):
        return 40 * self.size * self.window

    def bit(self, i):
        a = (-2 * self.r - i) % (self.period // 10)
        return (
            a < self.size * self.window
            and self.spacing // 4 <= a % self.spacing < self.spacing // 2
        )

    def hole(self, q):
        a, b = divmod(q, 2)
        return 10 * a + 1 + b * (4 + 2 * self.bit(a))

    def gap(self, q):
        return self.hole(q + 1) - self.hole(q)

    def coordinates(self, j, t):
        u = j + t
        q = 2 * ((u - 1) // 10)
        q += int(u >= self.hole(q + 1))
        return q, self.theta + j - q, u - self.hole(q)

    def pile(self, j, t):
        _, v, d = self.coordinates(j, t)
        if not d:
            return 0
        return self.gap(v - 1) - 1 - int(d == 1)

    def flux(self, j, t):
        _, v, d = self.coordinates(j, t)
        if not d:
            return self.gap(v - 1) - 2
        return -int(d >= 2)

    def prefix(self, j, t):
        q, v, d = self.coordinates(j, t)
        h = self.n + self.hole(q) + self.hole(v) - 2 * j
        if d:
            h += max(d, 2) - self.gap(v - 1)
        return h

    def start(self, i):
        return 10 * i * self.window + 1 - self.edge

    def row(self, t):
        """One Catalan completion, with unrestricted updates outside the strip."""
        a, c = (2, 8 * self.r + 2) if t % 2 else (3, 8 * self.r + 1)
        p = self.prefix(a, t)
        left = (1, p - 1) if t % 2 else (p, 0, 0)
        middle = tuple(self.pile(j, t) for j in range(a, c))
        right = (0, self.n - self.prefix(c, t)) + (0,) * (self.n - c - 2)
        return left + middle + right

    def distinct_row(self, t):
        """Use only the free exterior to distinguish every time modulo period."""
        if self.r < 16:
            raise ValueError("the extra digits require r >= 16")
        x = list(self.row(t))
        c = 8 * self.r + 1 + t % 2
        q = 2 * self.r + 6
        rest = x[c + 1] - 6 * q
        phase = t % self.period
        for i in range(q):
            a = c + 4 * i
            x[a : a + 4] = [1] * 4
            x[a + phase % 4] = 3
            phase //= 4
        x[c + 4 * q : c + 4 * q + 2] = [0, rest]
        return tuple(x)

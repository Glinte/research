"""One wall recursion for raw addresses and paired even addresses."""

from functools import cache

from wall_even import Label


class Units:
    """Unit 1 is a paired half-clock. Unit 2 uses ordinary clocks at any mass."""

    def __init__(self, unit=1):
        if unit not in (1, 2):
            raise ValueError("use paired (1) or ordinary (2) wall units")
        self.unit = unit
        self.label = cache(self._label)
        self.inside = cache(self._inside)

    def _label(self, name):
        if not name:
            return Label((), self.unit, 0)
        x, v = name[:-1], name[-1]
        y, c, span = self.label(x)
        if v < span:
            return Label(y+(span-1-v,), c+self.unit-1, 0)
        m = c+v-span
        z, d = self.outside(m, y)
        row = self.label(z)
        return Label(row.mate+(row.length(m),), m+1, d+1-self.unit)

    def short(self, m, name):
        x, v = name[:-1], name[-1]
        row = self.label(x)
        return row.mate+(row.length(m)-v,), self.unit

    def outside(self, m, name):
        """Raw W is already the search edge. Paired W uses induced J below."""
        if self.unit == 2:
            return self.inside(m, name)
        if not name:
            return (), 1
        if name[-1]:
            return self.short(m, name)
        x, d = self.inside(m, name[:-1])
        return x+(0,), d+1

    def _inside(self, m, name):
        """Paired J at positive L, or raw W at every address."""
        if not name:
            return (), self.unit
        if name[-1]:
            return self.short(m, name)
        x = name[:-1]
        elapsed = 0
        while True:
            y, d = self.inside(m, x)
            if x == y:
                return name, self.unit+2*elapsed+d
            elapsed += d
            z, c, span = self.label(y)
            if c < m:
                return y+(0,), self.unit+elapsed
            if y == z:
                return name, self.unit+2*elapsed+span
            elapsed += span
            x = z

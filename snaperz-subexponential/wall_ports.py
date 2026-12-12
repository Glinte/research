"""Contract all the interval reflections in a stack and in recursive calls."""

from functools import cache

from wall_stacks import Count, Stacks


class Ports(Stacks):
    def __init__(self):
        super().__init__()
        self.old = cache(self._old)

    def _outside(self, mass, name):
        if not name or name[-1]:
            return super()._outside(mass, name)
        j, elapsed = self.old(mass, name[:-1])
        return j + (0,), elapsed+2

    def exterior(self, mass, i, t):
        """External partner at the same port number, with its actual duration."""
        if t:
            j, d = self.outside(mass-t, i)
            return j, d+t-2
        j, d = self.old(mass, i)
        return j, d+2

    def through(self, mass, i, t):
        """Other end, duration and number of low positive-run edges."""
        b, g = self.birth(i)
        size = mass-b+1
        q, s = divmod(g-1-t, size)
        low = q+1
        short = q + (t > 0) + (s > 0)
        return self.turn(i), s, (size-2)*low+2*short, low

    def _old(self, mass, name):
        """Outside edge induced on addresses that already existed at mass-1."""
        if not name:
            return (), 2
        i, t = name[:-1], name[-1]
        if t > 1:
            return self.outside(mass, name)

        elapsed = 2*t
        while True:
            j, d = self.exterior(mass, i, t)
            if j == i:
                return name, 2*elapsed+d
            elapsed += d
            b, g = self.birth(j)
            if b < mass-1:
                if t == 0 or mass-b+g > 2:
                    return j + (t,), elapsed+2*t
                k, s, d = self.turn(j), 1, 2
            else:
                k, s, d, _ = self.through(mass, j, t)
            if (k, s) == (j, t):
                return name, 2*elapsed+d
            elapsed += d
            i, t = k, s

    def count(self, mass, width=None):
        if width is None:
            width = mass
        if not (type(mass) is int and type(width) is int and 3 <= width <= mass):
            return super().count(mass, width)
        i, t = (0,)*(width-3), 0
        steps = visits = runs = 0
        cross = True
        while True:
            j, d = self.exterior(mass, i, t)
            k, s, length, low = self.through(mass, i, t)
            b, _ = self.birth(i)
            steps += d+length
            visits += (d+1 if t else 0) + (mass-b)*low
            runs += (t > 0)+low
            v = (k, s) if cross else (j, t)
            if v == (i, t):
                return Count(steps, visits, runs)
            i, t = v
            cross = not cross

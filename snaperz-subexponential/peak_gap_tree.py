"""Generate precisely the packed A/P component, using integer fibre intervals."""

from collections import Counter
from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from peak_gap_release import last


def reverse_stopped(x):
    """Q, the inverse sweep through the initial last occupied site."""
    j = last(x)+1
    return inverse_sweep(x[:j]) + x[j:]


def maxima(successor, site):
    """Assign the maximum last site of each ordinary permutation cycle."""
    out = [-1]*len(successor)
    for i, r in enumerate(site):
        if out[i] >= 0:
            continue
        top = r
        j = successor[i]
        while j != i:
            top = max(top, site[j])
            j = successor[j]
        j = i
        while out[j] < 0:
            out[j] = top
            j = successor[j]
    return out


@dataclass
class Component:
    """Rows are addressed from zero. The packed root has index zero."""

    width: int
    ordinary: list
    stopped: list
    site: list
    top: list

    @classmethod
    def packed(cls, width):
        if type(width) is not int or width < 1:
            raise ValueError("positive width required")
        out = cls(1, [0], [0], [0], [0])
        for _ in range(width-1):
            out = out.extend()
        return out

    def census(self):
        """Counts by trailing permanent zeros. Zero gives the erodible count."""
        return Counter(self.width-1-b for b in self.top)

    def extend(self):
        """Append one rank, enumerating contiguous intervals at each row."""
        offset = []
        site = []
        for b, top in zip(self.site, self.top):
            offset.append(len(site)-b)
            site.extend(range(b, top+2))
        a = []
        p = []
        for u, b in enumerate(self.site):
            v = self.ordinary[u]
            r = self.site[v]
            w = self.stopped[u]
            p.append(offset[w]+self.site[w])
            a.append(p[-1] + (r >= b))
            for q in range(b+1, self.top[u]+2):
                new = offset[v]+r
                if q >= r+2:
                    new = offset[v]+q
                p.append(new)
                a.append(new + (q == r))
        return Component(self.width+1, a, p, site, maxima(a, site))

    def packed_count(self):
        """Read a packed period and terminal visits in the materialized table."""
        i = ticks = visits = 0
        while True:
            visits += self.site[i] == self.width-1
            ticks += 1
            i = self.ordinary[i]
            if not i:
                return ticks, visits

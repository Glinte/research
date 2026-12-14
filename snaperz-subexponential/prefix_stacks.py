"""Close the projected root component without expanding stacks of run labels."""

from dataclasses import dataclass
from math import comb
from typing import NamedTuple

from wall_ports import Ports


class Band(NamedTuple):
    prefix: tuple
    digits: range


def band(table, mass, i, u):
    """The internal component of (i,u), as one or two integer progressions."""
    b, g = table.birth(i)
    length = mass - b + g
    if mass <= b or not 0 <= u < length:
        raise ValueError("outside the stack")
    other = table.turn(i)
    if mass == b+1:
        if not g:
            return (Band(i, range(1)),)
        if i == other and g % 2 == 0:
            return (Band(i, range(length)),)
        a = Band(i, range(u % 2, length, 2))
        b2 = Band(other, range((g-1-u) % 2, length, 2))
        return (a,) if i == other else (a, b2)
    if not u and not g:
        return (Band(i, range(1)),)
    if not u and g == 1:
        digits = range(1)
    else:
        digits = range(int(g < 2), length)
    a = Band(i, digits)
    return (a,) if i == other else (a, Band(other, digits))


def below(digits, stop):
    """Number of members below stop. The range can exceed sys.maxsize."""
    return max(0, (min(digits.stop, stop)-digits.start+digits.step-1)//digits.step)


@dataclass
class Summary:
    bands: set
    runs: tuple
    rows: tuple
    positive: tuple

    def completions(self):
        d = len(self.rows)-1
        return sum(count * ((s+1)*comb(2*d-s, d)//(d+1))
                   for s, count in enumerate(self.rows))

    def addresses(self):
        """Expand only on request, for small tests."""
        for i, digits in self.bands:
            for u in digits:
                yield i+(u,)


def projected(m, d, table=None):
    """m >= 3 visible cells, d >= 2 hidden cells. All excesses share one search."""
    if type(m) is not int or type(d) is not int or m < 3 or d < 2:
        raise ValueError("need >=3 visible and >=2 hidden cells")
    if table is None:
        table = Ports()
    mass = m+d
    seen = set()
    todo = []

    def add(i, u):
        for part in band(table, mass, i, u):
            if part not in seen:
                seen.add(part)
                todo.append(part)

    add((0,)*(m-3), 0)
    runs = [0]*(d+1)
    positive = [0]*(d+1)
    rows = [0]*(d+1)
    while todo:
        i, digits = todo.pop()
        b, g = table.birth(i)
        low = below(digits, g)
        high = accumulated = 0
        for r in range(b+1, mass+1):
            # One possible new high digit. Its external positive edge is
            # determined by the narrower zero matching at mass r-1.
            accumulated += high
            u = r-b+g-1
            if u in digits:
                k, duration = table.outside(r-1, table.turn(i))
                j = table.turn(k)
                add(j, table.zeros(r-1, j))
                accumulated += duration
                high += 1
            p = (r-b)*low + accumulated
            z = low+high
            if 0 in digits:
                base, duration = table.outside(r, i+(0,))
                add(base[:-1], 0)
                z += duration-2
            runs[r-m] += low+high
            positive[r-m] += p
            rows[r-m] += p+z
    return Summary(seen, tuple(runs), tuple(rows), tuple(positive))

"""Translate arbitrary suffix periods across the stays of a lower leaf."""

from dataclasses import dataclass

from terminal_recursion_growth import tree
from terminal_recursion_heads import Heads


@dataclass(frozen=True)
class Orbit:
    period: int
    visits: int
    peak: int
    heads: int


class Suffixes:
    """Head cycles and maximum stopped clocks through the chosen suffix mass."""

    def __init__(self, limit):
        if type(limit) is not int or limit < 3:
            raise ValueError("suffix limit at least three required")
        self.limit = limit
        self.margins = {2: 1}
        self.orbits = {}
        leaves, labels, clocks = tree(2), [()], [1]
        for m in range(3, limit+1):
            c = leaves.growth()
            self.margins[m] = max(t+d for t, d in zip(clocks, c.duration))
            for i, leaf in enumerate(labels):
                for b in (0, 1):
                    if (leaf, b) in self.orbits:
                        continue
                    cycle = []
                    peak = period = visits = 0
                    j, head = i, b
                    while True:
                        cycle.append((labels[j], head))
                        peak = max(peak, c.heights[j]+bool(head or c.stays[j]))
                        (j, head), a, v = c.advance(j, head)
                        period += a
                        visits += v
                        if (j, head) == (i, b):
                            break
                    record = Orbit(period, visits, peak, len(cycle))
                    for state in cycle:
                        self.orbits[state] = record
            if m < limit:
                names, lengths = [], []
                for i, (leaf, t) in enumerate(zip(labels, clocks)):
                    g = c.stays[i]
                    names.extend(leaf+(k,) for k in range(g+2))
                    lengths.extend([t+1, t+c.duration[i]])
                    lengths.extend(t+2-k for k in range(2, g+2))
                leaves, labels, clocks = c.grow(), names, lengths


class Translated(Heads):
    def __init__(self, suffixes, cache_size=None):
        super().__init__(cache_size)
        self.suffixes = suffixes

    def skip(self, i, head, target=None, backward=False):
        """Use one integer division for any whole suffix laps in the safe range."""
        table = self.suffixes
        for m in range(min(table.limit, len(i)+2), 2, -1):
            cut = len(i)-m+2
            anchor = i[cut]-1
            if anchor < table.margins[m]:
                continue
            p, suffix = i[:cut], i[cut+1:]
            orbit = table.orbits[suffix, head]
            height = self.height(p)
            if target is not None and height+orbit.peak >= target:
                continue
            if backward:
                room = anchor-table.margins[m]
            else:
                # The packed target can only occur at a final child number.
                room = self.stays(p)-anchor-(target is None)
            copies = room//orbit.period
            if copies > 0:
                elapsed = copies*orbit.period
                k = i[cut]-elapsed if backward else i[cut]+elapsed
                visits = copies*orbit.visits if height == len(p)+1 else 0
                return (p+(k,)+suffix, head), elapsed, visits
        return None

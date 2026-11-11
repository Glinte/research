"""Compile the proved seven-cell channel edges with quadratic weights.

This is a partial native first-return graph. Other section edges are not
present, so its component sums are passage weights, not ordinary periods.
"""

from bisect import bisect_right
from dataclasses import dataclass

from polynomial_interval_orbits import Weight, add, multiply, pairing


def scale(polynomial, coefficient):
    return tuple(coefficient * x for x in polynomial)


@dataclass(frozen=True)
class Chart:
    q0: int
    count: int
    source_lo: int
    target_lo: int

    @property
    def source_hi(self):
        return self.source_lo + self.count - 1

    @property
    def target_hi(self):
        return self.target_lo + self.count - 1


class ChannelIntervals:
    def __init__(self, mass):
        if type(mass) is not int or mass < 0:
            raise ValueError('nonnegative integer mass required')
        self.mass = mass
        self.maximum_q = (mass - 28) // 4
        counts = [(q0, max(0, (self.maximum_q - q0) // 5 + 1)) for q0 in range(5, 10)]
        self.edges = sum(count for _, count in counts)
        self.size = 2 * self.edges
        self.charts, self.pairings, sources, targets = [], [], [], []
        start = 1
        for q0, count in counts:
            if not count:
                continue
            chart = Chart(q0, count, start, start + self.edges)
            self.charts.append(chart)
            self.pairings.append(pairing(chart.source_lo, chart.source_hi,
                                         chart.target_lo, chart.target_hi, -1))
            q = (q0 - 5 * start, 5)
            k0 = (mass - 4 * q0 - 23) // 5
            k = (k0 + 4 * start, -4)
            a = mass - 4 * q0 - 9 - 5 * k0
            clock = add(add(multiply(k, add(scale(q, mass + 12), (5,))), scale(q, 4)), (a + 9,))
            visits = add(scale(multiply(q, k), 5), (4,))
            returns = add(multiply(k, add(scale(q, 8), (2,))), (7,))
            sources.append(Weight(chart.source_lo, chart.source_hi, (clock, visits, returns, (1,))))
            targets.append(Weight(chart.target_lo, chart.target_hi, ((0,),) * 4))
            start += count
        self.weights = sources + targets
        self.by_residue = {chart.q0 % 5: chart for chart in self.charts}
        self.source_starts = [chart.source_lo for chart in self.charts]

    def rank_source(self, q):
        if type(q) is not int or not 5 <= q <= self.maximum_q:
            raise ValueError('q outside this channel mass shell')
        chart = self.by_residue[q % 5]
        return chart.source_lo + (q - chart.q0) // 5

    def _locate(self, rank):
        if type(rank) is not int or not 1 <= rank <= self.size:
            raise ValueError('rank outside the partial return graph')
        target = rank > self.edges
        local = rank - self.edges if target else rank
        chart = self.charts[bisect_right(self.source_starts, local) - 1]
        offset = chart.target_hi - rank if target else rank - chart.source_lo
        return chart, chart.q0 + 5 * offset, target

    def mate(self, rank):
        chart, _, _ = self._locate(rank)
        return chart.source_lo + chart.target_hi - rank

    def state(self, rank):
        _, q, target = self._locate(rank)
        a = self.mass - 4 * q - 9
        if not target:
            return (1, 2, 0, 2, 4 * q, a, 4)
        k, residue = divmod(a - 14, 5)
        return (1, 1, 5 * k + 12, 4 * q, 3, 4, residue + 2)

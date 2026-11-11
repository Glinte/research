"""Compile consecutive proved seven-cell returns into weighted interval paths.

Each path has two or three native first-return edges. Missing outgoing
edges at its final endpoint prevent treating a path weight as a period.
"""

from bisect import bisect_right
from dataclasses import dataclass

from polynomial_interval_orbits import Weight, add, pairing
from seven_channel_intervals import ChannelIntervals, scale


@dataclass(frozen=True)
class Stage:
    kind: str
    q0: int
    lo: int
    hi: int


class ChannelPaths:
    def __init__(self, mass):
        self.base = ChannelIntervals(mass)
        self.mass, self.components = mass, self.base.edges
        self.pairings, self.weights = list(self.base.pairings), list(self.base.weights)
        self.extra, self.by_chart = [], {}
        self.native_edges = self.base.edges
        cursor = self.base.size + 1
        for i, chart in enumerate(self.base.charts):
            k0 = (mass - 4 * chart.q0 - 23) // 5
            e = mass - 4 * chart.q0 - 21 - 5 * k0
            stages = []
            for kind in (('intermediate', 'end') if e <= 4 else ('end',)):
                stage = Stage(kind, chart.q0, cursor, cursor + chart.count - 1)
                self.extra.append(stage)
                stages.append(stage)
                cursor += chart.count
            self.by_chart[chart.q0] = tuple(stages)
            previous_lo, previous_hi = chart.target_lo, chart.target_hi
            source_pieces = []
            for stage in stages:
                self.pairings.append(pairing(previous_lo, previous_hi, stage.lo, stage.hi))
                q = (chart.q0 + 5 * previous_hi, -5)
                if stage.kind == 'intermediate':
                    polynomials = ((2,), (0,), (1,), (1,))
                else:
                    minus_one = add(q, (-1,))
                    correction = -2 if e <= 4 else 0
                    polynomials = (add(scale(minus_one, mass + 12), (correction,)),
                                   scale(minus_one, 5), add(scale(minus_one, 8), (-int(e <= 4),)),
                                   (1,))
                source_pieces.append(Weight(previous_lo, previous_hi, polynomials))
                previous_lo, previous_hi = stage.lo, stage.hi
                self.native_edges += chart.count
            self.weights[len(self.base.charts) + i] = source_pieces[0]
            self.weights.extend(source_pieces[1:])
            self.weights.append(Weight(previous_lo, previous_hi, ((0,),) * 4))
        self.size = cursor - 1
        self.extra_starts = [stage.lo for stage in self.extra]
        self.weights.sort(key=lambda w: w.lo)

    def rank_source(self, q):
        return self.base.rank_source(q)

    def stages(self, q):
        source = self.base.rank_source(q)
        chart = self.base.by_residue[q % 5]
        offset = (q - chart.q0) // 5
        return (source, self.base.mate(source)) + tuple(stage.hi - offset
                                                       for stage in self.by_chart[chart.q0])

    def state(self, rank):
        if type(rank) is not int or not 1 <= rank <= self.size:
            raise ValueError('rank outside the native partial paths')
        if rank <= self.base.size:
            return self.base.state(rank)
        stage = self.extra[bisect_right(self.extra_starts, rank) - 1]
        q = stage.q0 + 5 * (stage.hi - rank)
        a = self.mass - 4 * q - 9
        k, residue = divmod(a - 14, 5)
        b, e = 5 * k + 12, residue + 2
        if stage.kind == 'intermediate':
            return (1, b, 0, 4 * q - 1, 3, 4, e + 2)
        return (1, 1, b, 4, 3, 4 * q, e)

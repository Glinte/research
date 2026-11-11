"""Complete exact periods of H(a,b,c,d), at binary mass.

Positive suffixes use a forward-closed collection of whole core charts
and weighted interval components. A zero-headed suffix separates the
six-cycle prefix from an independently countable three-cell suffix.
"""

from collections import Counter
from dataclasses import dataclass
from math import lcm

from eight_prefix_four_controller import CUTS, FIELDS, count_until_core, physical
from eight_prefix_four_section import BOUND, CHART_BOUND, MODULUS, address, chart, compile_chart
from four_cell_dynamics import FourCellOrbit
from polynomial_interval_orbits import Weight, marked_orbit_sum, pairing, substitute
from six_interval_counter import restrict, value


@dataclass(frozen=True)
class Arc:
    lo: int
    hi: int
    sign: int
    shift: int
    weights: tuple

    @property
    def image(self):
        return tuple(sorted((self.sign*self.lo+self.shift, self.sign*self.hi+self.shift)))


def target_parts(domain, endpoint):
    pending = [(domain, 0)]
    while pending:
        region, i = pending.pop()
        if i == 4:
            sample = tuple(value(x, region[0]) for x in endpoint)
            key, _ = address(sample)
            if endpoint[key[0]][0] or endpoint[key[2]][0]:
                # A coordinate below 16 on a modulus-40 ray is a singleton.
                if region[1] != region[0]:
                    raise AssertionError('small varying target coordinate spans multiple residue points')
                for t in range(region[0], region[1]+1):
                    point = tuple(value(x, t) for x in endpoint)
                    yield (t, t), address(point)[0]
            else:
                yield region, key
            continue
        for low, high in ((0, CUTS[i]-1), (CUTS[i], BOUND-1), (BOUND, None)):
            part = restrict(region, endpoint[i], low, high)
            if part is not None:
                pending.append((part, i+1))


class SectionModel:
    def __init__(self, point, work=None, *, max_charts=None):
        self.source = tuple(point)
        source_key, _ = address(self.source)
        if max_charts is not None and (type(max_charts) is not int or max_charts < 1):
            raise ValueError('positive optional chart cap required')
        self.mass = sum(point)
        self.work = Counter() if work is None else work
        self.charts, local_arcs = {}, []
        pending, requested = [source_key], {source_key}
        while pending:
            key = pending.pop()
            if len(self.charts) >= CHART_BOUND:
                raise AssertionError('finite core-chart bound exceeded')
            if max_charts is not None and len(self.charts) >= max_charts:
                raise RuntimeError('core chart construction cap exceeded; no answer')
            domain, _ = chart(self.mass, key)
            if domain[0] > domain[1]:
                raise AssertionError('an empty core chart was reached')
            self.charts[key] = domain
            pieces = compile_chart(self.mass, key)
            self.work['compiled_core_charts'] += 1
            self.work['compiled_core_return_pieces'] += len(pieces)
            for piece in pieces:
                for region, target in target_parts(piece.domain, piece.endpoint):
                    free = [i for i in range(4) if i not in (target[0], target[2])]
                    slope, offset = piece.endpoint[free[0]]
                    if slope % MODULUS or (offset-target[4]) % MODULUS:
                        raise AssertionError('destination chart residue varies within a return interval')
                    parameter = slope//MODULUS, (offset-target[4])//MODULUS
                    local_arcs.append((key, region, target, parameter, piece.weights))
                    if target not in requested:
                        requested.add(target)
                        pending.append(target)

        cursor, self.offsets = 1, {}
        for key, (low, high) in sorted(self.charts.items()):
            self.offsets[key] = cursor-low
            cursor += high-low+1
        self.size = cursor-1
        self.root = self.rank(self.source)
        self.arcs = []
        for key, region, target, parameter, weights in local_arcs:
            source_offset, target_offset = self.offsets[key], self.offsets[target]
            lo, hi = (x+source_offset for x in region)
            sign, shift = parameter[0], parameter[1]+target_offset-parameter[0]*source_offset
            if lo == hi:
                sign, shift = 1, value(parameter, region[0])+target_offset-lo
            if sign not in (-1, 1):
                raise AssertionError('core return is not a ranked interval isometry')
            polynomials = tuple(substitute(p, 1, -source_offset) for p in weights)+((1,),)
            arc = Arc(lo, hi, sign, shift, polynomials)
            target_low, target_high = (x+target_offset for x in self.charts[target])
            if arc.image[0] < target_low or arc.image[1] > target_high:
                raise AssertionError('core return image leaves its destination chart')
            self.arcs.append(arc)
        self.arcs.sort(key=lambda arc: arc.lo)
        for intervals in ([(arc.lo, arc.hi) for arc in self.arcs], sorted(arc.image for arc in self.arcs)):
            cursor = 1
            for lo, hi in intervals:
                if lo != cursor:
                    raise AssertionError('core source/images do not partition the complete model')
                cursor = hi+1
            if cursor != self.size+1:
                raise AssertionError('incomplete core interval permutation')
        self.pairings, self.weights = [], []
        for arc in self.arcs:
            g = pairing(arc.lo, arc.hi, *arc.image, arc.sign)
            if not g.identity:
                self.pairings.append(g)
            self.weights.append(Weight(arc.lo, arc.hi, arc.weights))
        self.work['ranked_core_pieces'] += len(self.arcs)
        self.work['maximum_core_model_bits'] = max(self.work['maximum_core_model_bits'], self.size.bit_length())

    def rank(self, point):
        key, parameter = address(point)
        if (sum(point) != self.mass or key not in self.charts
                or not self.charts[key][0] <= parameter <= self.charts[key][1]):
            raise ValueError('point outside this core model')
        return self.offsets[key]+parameter

    def unrank(self, rank):
        if type(rank) is not int or not 1 <= rank <= self.size:
            raise ValueError('rank outside this core model')
        for key, (low, high) in self.charts.items():
            parameter = rank-self.offsets[key]
            if low <= parameter <= high:
                return tuple(value(x, parameter) for x in chart(self.mass, key)[1])
        raise AssertionError('core rank has no chart')

    def count(self):
        totals = marked_orbit_sum(self.size, self.pairings, self.weights, self.root, self.work)
        return dict(event='cycle', endpoint=physical(self.source), **dict(zip(FIELDS, totals[:4])), core_returns=totals[4])


def count(a, b, c, d, work=None, *, max_charts=None):
    source = (a, b, c, d)
    if any(type(x) is not int or x < 0 for x in source):
        raise ValueError('four nonnegative integer suffix coordinates required')
    if max_charts is not None and (type(max_charts) is not int or max_charts < 1):
        raise ValueError('positive optional chart cap required')
    work = Counter() if work is None else work
    if a == 0:
        orbit = FourCellOrbit((b, c, d), work)
        period = lcm(6, orbit.period)
        visits = orbit.terminal_visits(orbit.phase, orbit.period)*(period//orbit.period)
        return dict(event='cycle', endpoint=physical(source), elapsed=period, terminal_visits=visits,
                    head_one_returns=period//3, prefix_returns=period//6, core_returns=0)
    entrance = count_until_core(*source, work, bound=BOUND)
    if entrance['event'] == 'cycle':
        return dict(**entrance, core_returns=0)
    model = SectionModel(entrance['endpoint'][4:], work, max_charts=max_charts)
    answer = model.count()
    # A full cycle from the entrance phase already contains the entrance.
    answer['endpoint'] = physical(source)
    return answer

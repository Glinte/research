"""Complete binary-mass period counter on H(a,c,d)=(1,1,1,1,a,c,d).

The interior is a weighted three-cycle. Its invariant complement has
26 disjoint interval charts on each mass shell. The exact first-H map
becomes a finite interval permutation with affine clock weights there.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache

from five_cell_certificate import equal, match as box_match
from polynomial_interval_orbits import Weight, marked_orbit_sum, pairing, substitute
from seven_prefix_four_return import checked_point, compiled_returns, physical
from six_interval_counter import match, restrict, value


CUTS = (9, 15, 2)
FIELDS = ('elapsed', 'terminal_visits', 'head_one_returns', 'boundary_returns', 'sigma_visits')


def in_bulk(point):
    return all(x >= cut for x, cut in zip(point, CUTS))


@lru_cache(maxsize=1)
def verify_bulk():
    box = ((1, 1),)*3+tuple((cut, None) for cut in CUTS)
    covered = []
    for piece in compiled_returns()[0]:
        part, _ = box_match(box, tuple(((i, 0), low, high) for i, (low, high) in enumerate(piece.box)))
        if part is None:
            continue
        expected = ((-1, 1),)*3+((4, -6), (5, 13), (3, -7))
        if (part != box or not all(equal(x, y, part) for x, y in zip(piece.tail, expected))
                or piece.clock != {(): Fraction(7), (3,): Fraction(1)}
                or piece.visits != {(): Fraction(1)} or piece.returns != {(): Fraction(4)}):
            raise AssertionError('false bulk rotation or readout')
        covered.append(piece)
    if len(covered) != 1:
        raise AssertionError('bulk identity not covered exactly once')
    return True


@dataclass(frozen=True)
class Chart:
    key: tuple
    domain: tuple
    state: tuple
    free: int
    offset: int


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


def affine_weight(polynomial, source):
    # Source coordinates are affine in the chart parameter; native clocks
    # have degree one and the other native weights are constant.
    slope, offset = Fraction(0), Fraction(0)
    for monomial, coefficient in polynomial.items():
        if not monomial:
            offset += coefficient
        elif len(monomial) == 1:
            a, b = source[monomial[0]]
            slope += coefficient*a
            offset += coefficient*b
        else:
            raise AssertionError('nonaffine first-H weight')
    if slope.denominator != 1 or offset.denominator != 1:
        raise AssertionError('nonintegral first-H weight')
    return offset.numerator, slope.numerator


class SectionModel:
    def __init__(self, suffix_mass, work=None):
        if type(suffix_mass) is not int or suffix_mass < 0:
            raise ValueError('nonnegative integer suffix mass required')
        verify_bulk()
        self.mass = suffix_mass
        self.work = Counter() if work is None else work
        self.charts, cursor = {}, 1
        for small, cut in enumerate(CUTS):
            for fixed in range(cut):
                remaining = suffix_mass-fixed
                if remaining < 0:
                    continue
                free = [i for i in range(3) if i != small]
                state = [(0, fixed)]*3
                state[free[0]], state[free[1]] = (1, 0), (-1, remaining)
                domain = (0, remaining)
                for i in range(small):
                    domain = restrict(domain, state[i], CUTS[i], None)
                    if domain is None:
                        break
                if domain is None:
                    continue
                key = small, fixed
                self.charts[key] = Chart(key, domain, tuple(state), free[0], cursor-domain[0])
                cursor += domain[1]-domain[0]+1
        self.size = cursor-1
        self.arcs = []
        for chart in self.charts.values():
            original = ((0, 1),)*3+chart.state
            for piece in compiled_returns()[0]:
                region = chart.domain
                for expression, (low, high) in zip(original, piece.box):
                    region = restrict(region, expression, low, high)
                    if region is None:
                        break
                if region is None:
                    continue
                endpoint = tuple((0, offset) if index < 0 else (original[index][0], original[index][1]+offset)
                                 for index, offset in piece.tail[3:])
                weights = tuple(affine_weight(p, original) for p in (piece.clock, piece.visits, piece.returns))
                for target in self.charts.values():
                    small, fixed = target.key
                    part = restrict(region, endpoint[small], fixed, fixed)
                    for i in range(small):
                        if part is not None:
                            part = restrict(part, endpoint[i], CUTS[i], None)
                    if part is None:
                        continue
                    parameter = endpoint[target.free]
                    part = restrict(part, parameter, *target.domain)
                    if part is None:
                        continue
                    yes, no = match(part, ((chart.state[2], 1, 1),))
                    for domain, q_visit in [(p, 0) for p in no]+([(yes, 1)] if yes is not None else []):
                        lo, hi = (t+chart.offset for t in domain)
                        sign, shift = parameter[0], parameter[1]+target.offset-parameter[0]*chart.offset
                        if lo == hi:
                            sign, shift = 1, value(parameter, domain[0])+target.offset-lo
                        if sign not in (-1, 1):
                            raise AssertionError('first-H rank map is not an interval isometry')
                        polynomials = tuple(substitute(p, 1, -chart.offset) for p in weights)+((q_visit,), (q_visit,), (1,))
                        self.arcs.append(Arc(lo, hi, sign, shift, polynomials))
        self.arcs.sort(key=lambda arc: arc.lo)
        self.pairings, self.weights = [], []
        for intervals in ([(arc.lo, arc.hi) for arc in self.arcs], sorted(arc.image for arc in self.arcs)):
            cursor = 1
            for lo, hi in intervals:
                if lo != cursor:
                    raise AssertionError('first-H intervals do not partition the mass shell')
                cursor = hi+1
            if cursor != self.size+1:
                raise AssertionError('incomplete first-H interval permutation')
        for arc in self.arcs:
            g = pairing(arc.lo, arc.hi, *arc.image, arc.sign)
            if not g.identity:
                self.pairings.append(g)
            self.weights.append(Weight(arc.lo, arc.hi, arc.weights))
        self.work['prefix_charts'] += len(self.charts)
        self.work['prefix_interval_pieces'] += len(self.arcs)
        self.work['maximum_prefix_model_bits'] = max(self.work['maximum_prefix_model_bits'], self.size.bit_length())

    def rank(self, point):
        point = checked_point(point)
        if sum(point) != self.mass or in_bulk(point):
            raise ValueError('point outside the boundary mass shell')
        small = next(i for i, x in enumerate(point) if x < CUTS[i])
        chart = self.charts[small, point[small]]
        return point[chart.free]+chart.offset

    def unrank(self, rank):
        if type(rank) is not int or not 1 <= rank <= self.size:
            raise ValueError('rank outside the boundary mass shell')
        for chart in self.charts.values():
            parameter = rank-chart.offset
            if chart.domain[0] <= parameter <= chart.domain[1]:
                return tuple(value(x, parameter) for x in chart.state)
        raise AssertionError('rank has no chart')

    def totals(self, point):
        return marked_orbit_sum(self.size, self.pairings, self.weights, self.rank(point), self.work)

    def count(self, point):
        totals = self.totals(point)
        return dict(event='cycle', endpoint=physical(point), **dict(zip(FIELDS, totals[:5])))


def count(a, c, d, work=None):
    point = checked_point((a, c, d))
    verify_bulk()
    if in_bulk(point):
        fixed = (a, c-6, d+7) == (a, a, a)
        return dict(event='cycle', endpoint=physical(point), elapsed=a+7 if fixed else sum(point)+22,
                    terminal_visits=1 if fixed else 3, head_one_returns=4 if fixed else 12,
                    boundary_returns=0, sigma_visits=0)
    return SectionModel(sum(point), work).count(point)

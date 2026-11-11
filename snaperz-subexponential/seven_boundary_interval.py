"""Exact periods or first-corner passages using weighted interval components.

Inputs are Q(b,a,c) with b>=1 and at least two parameters >=64. A corner
is a Q state with at least two parameters below 64. The model is built
from a forward-closed set of whole Sigma charts; the interval component
algorithm selects the actual orbit within those charts.
"""

from collections import Counter
from dataclasses import dataclass
from math import lcm

from polynomial_interval_orbits import Weight, marked_orbit_sum, pairing, substitute
from seven_boundary_bulk import BOUND, checked_bound
from seven_boundary_bulk_passage import passage as bulk_passage
from seven_boundary_section import MODULUS, chart, compile_chart
from six_interval_counter import restrict, value


FIELDS = ('elapsed', 'terminal_visits', 'head_one_returns', 'boundary_returns', 'sigma_visits')


def physical(point):
    return (1, 1, point[0], 1, point[1], point[2], 1)


def checked_point(values, bound=BOUND):
    checked_bound(bound)
    if (len(values) != 3 or any(type(x) is not int or x < 0 for x in values)
            or values[0] < 1 or sum(x >= bound for x in values) < 2):
        raise ValueError(f'b>=1,a,c>=0 and at least two parameters >={bound} required')
    return tuple(values)


def chart_address(point, bound=BOUND):
    small = [i for i, x in enumerate(point) if x < bound]
    if len(small) != 1 or point[0] < 1:
        raise ValueError('one small parameter and positive b required for a Sigma chart')
    large = [i for i in range(3) if i != small[0]]
    return (small[0], point[small[0]], point[large[0]] % MODULUS), point[large[0]] // MODULUS


def target_parts(domain, endpoint, bound):
    pending = [(domain, 0)]
    while pending:
        region, index = pending.pop()
        if index == 3:
            yield region
            continue
        for low, high in ((0, bound-1), (bound, None)):
            part = restrict(region, endpoint[index], low, high)
            if part is not None:
                pending.append((part, index+1))


@dataclass(frozen=True)
class Arc:
    lo: int
    hi: int
    sign: int
    shift: int

    @property
    def image(self):
        return tuple(sorted((self.sign*self.lo+self.shift, self.sign*self.hi+self.shift)))


class SectionModel:
    def __init__(self, point, work=None, *, max_charts=None, bound=BOUND):
        self.source = checked_point(point, bound)
        self.bound = bound
        source_key, source_parameter = chart_address(self.source, bound)
        if max_charts is not None and (type(max_charts) is not int or max_charts < 1):
            raise ValueError('positive optional chart cap required')
        self.mass = sum(point)+4
        self.work = Counter() if work is None else work
        charts, corners, local_arcs, pending = {}, set(), [], [source_key]
        while pending:
            key = pending.pop()
            if key in charts:
                continue
            if max_charts is not None and len(charts) >= max_charts:
                raise RuntimeError('chart construction cap exceeded; no count supplied')
            domain, _ = chart(self.mass, *key, bound=bound)
            if domain[0] > domain[1]:
                raise AssertionError('empty chart was reached')
            charts[key] = domain
            pieces = compile_chart(self.mass, *key, bound=bound)
            self.work['compiled_charts'] += 1
            self.work['compiled_return_pieces'] += len(pieces)
            for piece in pieces:
                for region in target_parts(piece.domain, piece.endpoint, bound):
                    sample = tuple(value(x, region[0]) for x in piece.endpoint)
                    if sample[0] < 1 or sum(sample) != self.mass-4:
                        raise AssertionError('invalid section endpoint')
                    large = [i for i, x in enumerate(sample) if x >= bound]
                    if len(large) == 2:
                        target_key, _ = chart_address(sample, bound)
                        small = target_key[0]
                        if piece.endpoint[small][0] and region[0] != region[1]:
                            raise AssertionError('small target parameter varies on a nonsingleton interval')
                        slope, offset = piece.endpoint[large[0]]
                        if slope % MODULUS or (offset-target_key[2]) % MODULUS:
                            raise AssertionError('target chart residue is not constant')
                        target_parameter = slope//MODULUS, (offset-target_key[2])//MODULUS
                        pending.append(target_key)
                        kind = 'chart'
                    elif len(large) <= 1:
                        if region[0] != region[1]:
                            raise AssertionError('corner target collapsed a source interval')
                        target_key, target_parameter, kind = sample, None, 'corner'
                        corners.add(sample)
                    else:
                        raise AssertionError('compiled Sigma return stayed in the bulk')
                    local_arcs.append((key, region, kind, target_key, target_parameter, piece.weights))

        self.charts, self.offsets, cursor = charts, {}, 1
        for key in sorted(charts):
            low, high = charts[key]
            self.offsets[key] = cursor-low
            cursor += high-low+1
        self.corner_ranks = {point: cursor+i for i, point in enumerate(sorted(corners))}
        self.corners_by_rank = {rank: point for point, rank in self.corner_ranks.items()}
        self.size = cursor+len(corners)-1
        self.root = self.offsets[source_key]+source_parameter
        self.arcs, raw_weights = [], []
        for key, region, kind, target_key, target_parameter, polynomials in local_arcs:
            source_offset = self.offsets[key]
            lo, hi = (t+source_offset for t in region)
            if kind == 'chart':
                target_offset = self.offsets[target_key]
                sign, local_shift = target_parameter
                shift = local_shift+target_offset-sign*source_offset
                if lo == hi:
                    sign, shift = 1, value(target_parameter, region[0])+target_offset-lo
                if sign not in (-1, 1):
                    raise AssertionError('target rank is not an interval isometry')
                target_domain = tuple(t+target_offset for t in charts[target_key])
            else:
                sign, shift = 1, self.corner_ranks[target_key]-lo
                target_domain = (self.corner_ranks[target_key],)*2
            arc = Arc(lo, hi, sign, shift)
            if arc.image[0] < target_domain[0] or arc.image[1] > target_domain[1]:
                raise AssertionError('return image leaves its target chart')
            self.arcs.append(arc)
            weights = tuple(substitute(p, 1, -source_offset) for p in polynomials)
            # One positive Sigma visit per edge; corners carry only an
            # endpoint marker and its rank, not an outgoing return clock.
            raw_weights.append((lo, hi, weights+((1,), (0,), (0,))))
        for point, rank in self.corner_ranks.items():
            raw_weights.append((rank, rank, ((0,),)*5+((1,), (rank,))))
        raw_weights.sort()
        cursor, denominator = 1, 1
        for lo, hi, polynomials in raw_weights:
            if lo != cursor:
                raise AssertionError('source weights do not partition the whole model')
            cursor = hi+1
            for polynomial in polynomials:
                for coefficient in polynomial:
                    denominator = lcm(denominator, coefficient.denominator)
        if cursor != self.size+1:
            raise AssertionError('source weights omit model states')
        end = 0
        for lo, hi in sorted(arc.image for arc in self.arcs):
            if lo <= end:
                raise AssertionError('first-return images are not injective')
            end = hi
        self.denominator = denominator
        self.weights = [Weight(lo, hi, tuple(tuple(int(c*denominator) for c in p) for p in polynomials))
                        for lo, hi, polynomials in raw_weights]
        self.work['ranked_return_pieces'] += len(self.arcs)
        self.work['corner_vertices'] += len(corners)
        self.work['maximum_model_state_bits'] = max(self.work['maximum_model_state_bits'], self.size.bit_length())

    def rank(self, point):
        point = tuple(point)
        if point in self.corner_ranks:
            return self.corner_ranks[point]
        key, parameter = chart_address(point, self.bound)
        if (sum(point)+4 != self.mass or key not in self.charts
                or not self.charts[key][0] <= parameter <= self.charts[key][1]):
            raise ValueError('point outside this model')
        return self.offsets[key]+parameter

    def count(self):
        pairings, incoming = [], 0
        for arc in self.arcs:
            domains = [(arc.lo, arc.hi)]
            if arc.image[0] <= self.root <= arc.image[1]:
                predecessor = arc.sign*(self.root-arc.shift)
                domains = [(arc.lo, predecessor-1), (predecessor+1, arc.hi)]
                incoming += 1
            for lo, hi in domains:
                if lo <= hi:
                    ends = sorted((arc.sign*lo+arc.shift, arc.sign*hi+arc.shift))
                    g = pairing(lo, hi, *ends, arc.sign)
                    if not g.identity:
                        pairings.append(g)
        if incoming > 1:
            raise AssertionError('source has multiple incoming returns')
        self.work['cut_incoming_edges'] += incoming
        answer = marked_orbit_sum(self.size, pairings, self.weights, self.root, self.work)
        if any(value % self.denominator for value in answer):
            raise AssertionError('component weight division was not exact')
        answer = tuple(value//self.denominator for value in answer)
        counts, corner_count, label = answer[:5], answer[5], answer[6]
        if corner_count == 0:
            if label:
                raise AssertionError('cycle has a corner label')
            endpoint, event = self.source, 'cycle'
        elif corner_count == 1 and label in self.corners_by_rank:
            endpoint, event = self.corners_by_rank[label], 'exit'
        else:
            raise AssertionError('component has inconsistent terminal markers')
        return dict(event=event, endpoint=physical(endpoint), **dict(zip(FIELDS, counts)))


def count_until_corner(b, a, c, work=None, *, max_charts=None, bound=BOUND):
    source = checked_point((b, a, c), bound)
    if max_charts is not None and (type(max_charts) is not int or max_charts < 1):
        raise ValueError('positive optional chart cap required')
    work = Counter() if work is None else work
    point, prefix = source, None
    if min(source) >= bound:
        prefix = bulk_passage(*source, work, bound=bound)
        prefix['sigma_visits'] = int(prefix['event'] == 'exit')
        if prefix['event'] == 'cycle':
            return prefix
        point = tuple(prefix['endpoint'][i] for i in (2, 4, 5))
        if sum(x < bound for x in point) >= 2:
            return prefix
    result = SectionModel(point, work, max_charts=max_charts, bound=bound).count()
    if result['event'] == 'cycle':
        # A full period is independent of its starting phase. Adding the
        # entrance prefix would count it twice on a bulk-start query.
        result['endpoint'] = physical(source)
    elif prefix is not None:
        for name in FIELDS:
            result[name] += prefix[name]
    return result

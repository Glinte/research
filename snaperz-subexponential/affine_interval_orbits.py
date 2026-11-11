"""Interval-pairing orbit sums with piecewise affine integer-vector weights.

The pairing operations follow Agol--Hass--Thurston, Sections 4 and 6.
The affine transfer extension and its piece/bit bounds are proved in
affine-interval-orbits.md. No interval is expanded into its points.
"""

from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from math import gcd


@dataclass(frozen=True)
class Pairing:
    a: int
    b: int
    c: int
    d: int
    sign: int = 1

    def __post_init__(self):
        if (any(type(x) is not int for x in (self.a, self.b, self.c, self.d, self.sign))
                or self.a < 1 or self.c < self.a or self.b < self.a
                or self.d - self.c != self.b - self.a or self.sign not in (-1, 1)):
            raise ValueError('normalized equal-length integer intervals required')

    @property
    def identity(self):
        return self.a == self.c and (self.sign == 1 or self.a == self.b)

    @property
    def periodic(self):
        return self.sign == 1 and self.a < self.c <= self.b + 1

    def trim(self):
        if self.sign == 1 or self.b < self.c:
            return self
        center = self.a + self.d
        return Pairing(self.a, (center - 1) // 2, center // 2 + 1, self.d, -1)


def pairing(a, b, c, d, sign=1):
    return Pairing(a, b, c, d, sign) if a <= c else Pairing(c, d, a, b, sign)


@dataclass(frozen=True)
class Weight:
    lo: int
    hi: int
    slope: tuple
    offset: tuple

    def at(self, x):
        return tuple(a * x + b for a, b in zip(self.slope, self.offset))

    @property
    def signature(self):
        return self.slope, self.offset

    def resized(self, lo, hi):
        return Weight(lo, hi, self.slope, self.offset)

    def recoordinate(self, sign, shift):
        ends = (sign * self.lo + shift, sign * self.hi + shift)
        slope = tuple(sign * a for a in self.slope)
        return Weight(min(ends), max(ends), slope,
                      tuple(b - a * shift for a, b in zip(slope, self.offset)))


def _push(result, piece):
    if piece.lo > piece.hi:
        return
    if result and result[-1].hi + 1 == piece.lo and result[-1].signature == piece.signature:
        old = result.pop()
        piece = piece.resized(old.lo, piece.hi)
    result.append(piece)


def _clip(weights, lo, hi):
    return [w.resized(max(lo, w.lo), min(hi, w.hi))
            for w in weights if w.lo <= hi and w.hi >= lo]


def _recoordinate(piece, sign, shift):
    """New coordinate y=sign*x+shift, retaining the weight at old x."""
    return piece.recoordinate(sign, shift)


def overlay(pieces, lo, hi, dimension):
    """Sum overlapping affine pieces on [lo,hi], including zero gaps."""
    events = defaultdict(lambda: [0] * (2 * dimension))
    for w in pieces:
        left, right = max(lo, w.lo), min(hi, w.hi)
        if left > right:
            continue
        for i, value in enumerate(w.slope + w.offset):
            events[left][i] += value
            events[right + 1][i] -= value
    boundaries = sorted({lo, hi + 1, *events})
    active, result = [0] * (2 * dimension), []
    for left, stop in zip(boundaries, boundaries[1:]):
        active = [a + b for a, b in zip(active, events[left])]
        _push(result, Weight(left, stop - 1, tuple(active[:dimension]),
                            tuple(active[dimension:])))
    return result


def periodic_fold(weights, base, period, dimension):
    """Sum each input residue class onto [base,base+period-1]."""
    if type(period) is not int or period < 1:
        raise ValueError('positive integer period required')
    pieces = []
    for w in weights:
        cuts = sorted({base, base + period, base + (w.lo - base) % period,
                       base + (w.hi + 1 - base) % period})
        for left, stop in zip(cuts, cuts[1:]):
            first = -((left - w.lo) // period)
            last = (w.hi - left) // period
            count = max(0, last - first + 1)
            if count == 0:
                continue
            index_sum = (first + last) * count // 2
            pieces.append(Weight(left, stop - 1,
                                 tuple(a * count for a in w.slope),
                                 tuple(b * count + a * period * index_sum
                                       for a, b in zip(w.slope, w.offset))))
    return overlay(pieces, base, base + period - 1, dimension)


def transfer(weights, g, size, dimension, work):
    """Move range weights to smaller representatives, preserving orbit sums."""
    source = _clip(weights, g.c, g.d)
    retained = _clip(weights, 1, g.c - 1) + _clip(weights, g.d + 1, size)
    if g.sign == 1 and g.b >= g.c:
        moved = periodic_fold(source, g.a, g.c - g.a, dimension)
        work['periodic_weight_transfers'] += 1
    else:
        shift = g.a - g.c if g.sign == 1 else g.a + g.d
        moved = [_recoordinate(w, g.sign, shift) for w in source]
        work['isometric_weight_transfers'] += 1
    result = overlay(retained + moved, 1, size, dimension)
    if len(result) > len(weights) + 4:
        raise AssertionError('affine transfer exceeded the four-piece growth bound')
    work['maximum_weight_pieces'] = max(work['maximum_weight_pieces'], len(result))
    return result


def _transmit(g, h):
    if g.sign == 1:
        distance = g.c - g.a
        right_power = 1 + (h.c - g.c) // distance
        left_power = 1 + (h.a - g.c) // distance if h.a >= g.c else 0
        return pairing(h.a - left_power * distance, h.b - left_power * distance,
                       h.c - right_power * distance, h.d - right_power * distance, h.sign)
    center = g.a + g.d
    a, b, sign = h.a, h.b, -h.sign
    if h.a >= g.c:
        a, b, sign = center - h.b, center - h.a, h.sign
    return pairing(a, b, center - h.d, center - h.c, sign)


def _mergers(pairings, work):
    pairings = list(pairings)
    while True:
        merged = False
        for i, first in enumerate(pairings):
            if not first.periodic:
                continue
            for j in range(i + 1, len(pairings)):
                second = pairings[j]
                if not second.periodic:
                    continue
                work['merger_checks'] += 1
                t, u = first.c - first.a, second.c - second.a
                if min(first.d, second.d) - max(first.a, second.a) + 1 >= t + u:
                    left, right = min(first.a, second.a), max(first.d, second.d)
                    period = gcd(t, u)
                    pairings[i] = Pairing(left, right - period, left + period, right)
                    pairings.pop(j)
                    work['periodic_mergers'] += 1
                    merged = True
                    break
            if merged:
                break
        if not merged:
            return pairings


def _contract(pairings, weights, size, output, output_size, work):
    intervals = sorted((lo, hi) for g in pairings for lo, hi in ((g.a, g.b), (g.c, g.d)))
    covered = []
    for lo, hi in intervals:
        if covered and lo <= covered[-1][1] + 1:
            covered[-1] = covered[-1][0], max(hi, covered[-1][1])
        else:
            covered.append((lo, hi))
    weight_starts = [w.lo for w in weights]
    def clip(lo, hi):
        if lo > hi:
            return []
        index = max(0, bisect_right(weight_starts, lo) - 1)
        pieces = []
        while index < len(weights) and weights[index].lo <= hi:
            w = weights[index]
            if w.hi >= lo:
                pieces.append(w.resized(max(lo, w.lo), min(hi, w.hi)))
            index += 1
        return pieces
    live, mapping, cursor, new_size = [], [], 1, 0
    for lo, hi in covered + [(size + 1, size)]:
        if cursor < lo:
            for w in clip(cursor, lo - 1):
                _push(output, _recoordinate(w, 1, output_size + 1 - cursor))
            output_size += lo - cursor
            work['static_contractions'] += 1
        if lo <= hi:
            shift = new_size + 1 - lo
            mapping.append((lo, hi, shift))
            for w in clip(lo, hi):
                _push(live, _recoordinate(w, 1, shift))
            new_size += hi - lo + 1
        cursor = hi + 1
    starts = [lo for lo, _, _ in mapping]
    def coordinate(x):
        index = bisect_right(starts, x) - 1
        if index >= 0 and mapping[index][0] <= x <= mapping[index][1]:
            return x + mapping[index][2]
        raise AssertionError('pairing endpoint in a static interval')
    new_pairings = [Pairing(coordinate(g.a), coordinate(g.b), coordinate(g.c),
                           coordinate(g.d), g.sign) for g in pairings]
    return new_pairings, live, new_size, output_size


def _validate(size, pairings, weights):
    if type(size) is not int or size < 0:
        raise ValueError('nonnegative integer interval size required')
    dimension = len(weights[0].slope) if weights else 0
    cursor = 1
    for w in weights:
        if (w.lo != cursor or w.hi < w.lo or len(w.slope) != dimension
                or len(w.offset) != dimension or any(type(v) is not int
                                                    for v in w.slope + w.offset)):
            raise ValueError('affine integer weights must partition the whole interval')
        cursor = w.hi + 1
    if cursor != size + 1 or any(not isinstance(g, Pairing) or g.d > size for g in pairings):
        raise ValueError('weights or pairings outside the interval')
    return dimension


def orbit_sums(size, pairings, weights, work=None, *, max_rounds=None, _marker=False,
               _backend=None):
    """Return a compressed affine list, one output coordinate per orbit.

    The input weights must partition [1,size]. Each output point represents
    an orbit, but its coordinate is an internal label, not an original point.
    Singleton marker coordinates recover any specifically requested orbit.
    """
    work = Counter() if work is None else work
    pairings, weights = list(pairings), list(weights)
    # The polynomial extension shares this exact pairing schedule. Only
    # validation, weight transfers and marker readout vary by weight type.
    validate = _validate if _backend is None else _backend.validate
    move_weights = transfer if _backend is None else _backend.transfer
    find_marker = _marked_point if _backend is None else _backend.marked_point
    dimension = validate(size, pairings, weights)
    if max_rounds is None:
        # A conservative polynomial ceiling from the AHT complexity-drop
        # proof; an explicit caller cap may deliberately be smaller.
        max_rounds = 8 * (len(pairings) + 1)**3 * (size.bit_length() + 2)
    if type(max_rounds) is not int or max_rounds < 1:
        raise ValueError('positive iteration cap required')
    output, output_size = [], 0
    for _ in range(max_rounds):
        work['rounds'] += 1
        work['maximum_weight_pieces'] = max(work['maximum_weight_pieces'], len(weights))
        pairings = sorted(set(g for g in pairings if not g.identity),
                          key=lambda g: (g.d, -g.c, g.a, g.sign))
        if _marker:
            marked_weight, marked_point = find_marker(weights)
            kept = _root_component(pairings, marked_point)
            work['component_prunes'] += 1
            work['discarded_pairings'] += len(pairings) - len(kept)
            pairings = kept
            if not pairings:
                values = marked_weight.at(marked_point)
                result = (Weight(1, 1, (0,) * dimension, values) if _backend is None
                          else _backend.constant(1, 1, values))
                return dict(orbits=1, weights=[result])
        pairings, weights, size, output_size = _contract(
            pairings, weights, size, output, output_size, work)
        if size == 0:
            return dict(orbits=output_size, weights=output)
        pairings = [g.trim() for g in pairings]
        pairings = _mergers(pairings, work)
        index = min((i for i, g in enumerate(pairings) if g.d == size),
                    key=lambda i: pairings[i].c)
        maximal = pairings.pop(index)
        transformed = []
        for g in pairings:
            if g.c >= maximal.c:
                g = _transmit(maximal, g)
                work['transmissions'] += 1
            transformed.append(g)
        pairings = transformed
        shorter = max([maximal.c - 1] + [g.d for g in pairings])
        if shorter >= size:
            raise AssertionError('transmission did not expose a truncation')
        weights = move_weights(weights, maximal, size, dimension, work)
        if shorter >= maximal.c:
            removed = size - shorter
            pairings.append(Pairing(maximal.a, maximal.b - removed, maximal.c,
                                    shorter, 1) if maximal.sign == 1 else
                            Pairing(maximal.a + removed, maximal.b, maximal.c, shorter, -1))
        weights = _clip(weights, 1, shorter)
        size = shorter
        work['truncations'] += 1
    raise RuntimeError('interval orbit-counting round cap exceeded')


def _root_component(pairings, root):
    """Keep a necessary interval-overlap component, without visiting points."""
    if not pairings:
        return []
    parent = list(range(len(pairings)))
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    intervals = sorted((lo, hi, i) for i, g in enumerate(pairings)
                       for lo, hi in ((g.a, g.b), (g.c, g.d)))
    active, end, root_pair = None, -1, None
    for lo, hi, i in intervals:
        if lo <= root <= hi:
            root_pair = i
        if lo <= end:
            parent[find(i)] = find(active)
            end = max(end, hi)
        else:
            active, end = i, hi
    if root_pair is None:
        return []
    component = find(root_pair)
    return [g for i, g in enumerate(pairings) if find(i) == component]


def _marked_point(weights):
    answer = None
    for w in weights:
        slope, offset = w.slope[-1], w.offset[-1]
        if slope:
            numerator = 1 - offset
            if numerator % slope:
                continue
            point = numerator // slope
            if not w.lo <= point <= w.hi:
                continue
        elif offset == 1:
            if w.lo != w.hi:
                raise AssertionError('more than one marked point')
            point = w.lo
        else:
            continue
        if answer is not None:
            raise AssertionError('duplicate marked point')
        answer = w, point
    if answer is None:
        raise AssertionError('marked point was lost')
    return answer


def marked_orbit_sum(size, pairings, weights, root, work=None, *, max_rounds=None):
    """Sum the supplied affine weights on one specified orbit only."""
    if type(root) is not int or not 1 <= root <= size:
        raise ValueError('root must lie in the integer interval')
    work = Counter() if work is None else work
    pairings, weights = list(pairings), list(weights)
    _validate(size, pairings, weights)
    if not weights:
        raise ValueError('a full weight partition is required')
    dimension = len(weights[0].slope)
    marked = [Weight(w.lo, w.hi, w.slope + (0,), w.offset + (0,)) for w in weights]
    marked.append(Weight(root, root, (0,) * (dimension + 1), (0,) * dimension + (1,)))
    marked = overlay(marked, 1, size, dimension + 1)
    work['input_pairings'] += len(pairings)
    pairings = _root_component(pairings, root)
    work['selected_pairings'] += len(pairings)
    result = orbit_sums(size, pairings, marked, work, max_rounds=max_rounds, _marker=True)
    weight, point = _marked_point(result['weights'])
    return weight.at(point)[:-1]

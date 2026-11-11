"""Interval-pairing orbit sums with dense integer-polynomial vector weights.

The degree may be an input parameter. Pairing operations are shared with
the affine counter; polynomial transfers preserve degree and the same
four-piece growth bound. See polynomial-interval-orbits.md.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from math import comb

import affine_interval_orbits as engine
from affine_interval_orbits import Pairing, pairing


def trim(polynomial):
    values = list(polynomial)
    while len(values) > 1 and values[-1] == 0:
        values.pop()
    return tuple(values) or (0,)


def add(first, second):
    result = [0] * max(len(first), len(second))
    for i, value in enumerate(first):
        result[i] += value
    for i, value in enumerate(second):
        result[i] += value
    return trim(result)


def multiply(first, second):
    result = [0] * (len(first) + len(second) - 1)
    for i, a in enumerate(first):
        for j, b in enumerate(second):
            result[i + j] += a * b
    return trim(result)


def evaluate(polynomial, x):
    answer = 0
    for coefficient in reversed(polynomial):
        answer = answer * x + coefficient
    return answer


def substitute(polynomial, scale, offset):
    """Return p(scale*x+offset), in ascending monomial coefficients."""
    result = (0,)
    for coefficient in reversed(polynomial):
        result = add(multiply(result, (offset, scale)), (coefficient,))
    return result


def power_prefix(stop, degree):
    """Integer power sums P_k(stop), with P_k(n+1)-P_k(n)=n**k.

    This polynomial extension is valid for negative stop as well. It
    computes every k<=degree by exact integer divisions, without Bernoulli
    tables or an iteration up to stop.
    """
    result, power = [], stop
    for k in range(degree + 1):
        numerator = power - sum(comb(k + 1, j) * result[j] for j in range(k))
        value, remainder = divmod(numerator, k + 1)
        if remainder:
            raise AssertionError('power-sum division was not exact')
        result.append(value)
        power *= stop
    return tuple(result)


@dataclass(frozen=True)
class Weight:
    lo: int
    hi: int
    polynomials: tuple

    def __post_init__(self):
        if (type(self.lo) is not int or type(self.hi) is not int
                or any(not p or any(type(c) is not int for c in p) for p in self.polynomials)):
            raise ValueError('integer endpoints and nonempty integer coefficient lists required')
        object.__setattr__(self, 'polynomials', tuple(trim(p) for p in self.polynomials))

    @property
    def signature(self):
        return self.polynomials

    @property
    def degree(self):
        return max((len(p) - 1 for p in self.polynomials), default=0)

    def at(self, x):
        return tuple(evaluate(p, x) for p in self.polynomials)

    def resized(self, lo, hi):
        return Weight(lo, hi, self.polynomials)

    def recoordinate(self, sign, shift):
        ends = (sign * self.lo + shift, sign * self.hi + shift)
        return Weight(min(ends), max(ends),
                      tuple(substitute(p, sign, -sign * shift) for p in self.polynomials))


def constant(lo, hi, values):
    return Weight(lo, hi, tuple((value,) for value in values))


def overlay(pieces, lo, hi, dimension):
    events = defaultdict(lambda: [(0,)] * dimension)
    for w in pieces:
        left, right = max(lo, w.lo), min(hi, w.hi)
        if left > right:
            continue
        for i, polynomial in enumerate(w.polynomials):
            events[left][i] = add(events[left][i], polynomial)
            events[right + 1][i] = add(events[right + 1][i], tuple(-c for c in polynomial))
    boundaries = sorted({lo, hi + 1, *events})
    active, result = [(0,)] * dimension, []
    for left, stop in zip(boundaries, boundaries[1:]):
        active = [add(a, b) for a, b in zip(active, events[left])]
        engine._push(result, Weight(left, stop - 1, tuple(active)))
    return result


def periodic_fold(weights, base, period, dimension):
    if type(period) is not int or period < 1:
        raise ValueError('positive integer period required')
    pieces = []
    for w in weights:
        cuts = sorted({base, base + period, base + (w.lo - base) % period,
                       base + (w.hi + 1 - base) % period})
        powers = [period**k for k in range(w.degree + 1)]
        for left, stop in zip(cuts, cuts[1:]):
            first = -((left - w.lo) // period)
            last = (w.hi - left) // period
            if last < first:
                continue
            before, after = power_prefix(first, w.degree), power_prefix(last + 1, w.degree)
            moments = tuple(b - a for a, b in zip(before, after))
            polynomials = []
            for p in w.polynomials:
                target = [0] * len(p)
                for i, coefficient in enumerate(p):
                    for j in range(i + 1):
                        target[j] += coefficient * comb(i, j) * powers[i - j] * moments[i - j]
                polynomials.append(trim(target))
            pieces.append(Weight(left, stop - 1, tuple(polynomials)))
    return overlay(pieces, base, base + period - 1, dimension)


def transfer(weights, g, size, dimension, work):
    source = engine._clip(weights, g.c, g.d)
    retained = engine._clip(weights, 1, g.c - 1) + engine._clip(weights, g.d + 1, size)
    if g.sign == 1 and g.b >= g.c:
        moved = periodic_fold(source, g.a, g.c - g.a, dimension)
        work['periodic_weight_transfers'] += 1
    else:
        shift = g.a - g.c if g.sign == 1 else g.a + g.d
        moved = [w.recoordinate(g.sign, shift) for w in source]
        work['isometric_weight_transfers'] += 1
    result = overlay(retained + moved, 1, size, dimension)
    if len(result) > len(weights) + 4:
        raise AssertionError('polynomial transfer exceeded the four-piece growth bound')
    degree = max((w.degree for w in result), default=0)
    if degree > max((w.degree for w in weights), default=0):
        raise AssertionError('weight transfer increased polynomial degree')
    work['maximum_weight_degree'] = max(work['maximum_weight_degree'], degree)
    work['maximum_weight_pieces'] = max(work['maximum_weight_pieces'], len(result))
    return result


def validate(size, pairings, weights):
    if type(size) is not int or size < 0:
        raise ValueError('nonnegative integer interval size required')
    dimension = len(weights[0].polynomials) if weights else 0
    cursor = 1
    for w in weights:
        if (not isinstance(w, Weight) or w.lo != cursor or w.hi < w.lo
                or len(w.polynomials) != dimension):
            raise ValueError('polynomial weights must partition the entire interval')
        cursor = w.hi + 1
    if cursor != size + 1 or any(not isinstance(g, Pairing) or g.d > size for g in pairings):
        raise ValueError('weights or pairings outside the interval')
    return dimension


def marked_point(weights):
    answer = None
    for w in weights:
        marker = w.polynomials[-1]
        if marker == (0,):
            continue
        if marker != (1,) or w.lo != w.hi or answer is not None:
            raise AssertionError('singleton marker was not preserved')
        answer = w, w.lo
    if answer is None:
        raise AssertionError('marked point was lost')
    return answer


class _Backend:
    validate = staticmethod(validate)
    transfer = staticmethod(transfer)
    marked_point = staticmethod(marked_point)
    constant = staticmethod(constant)


def orbit_sums(size, pairings, weights, work=None, *, max_rounds=None):
    work = Counter() if work is None else work
    weights = list(weights)
    work['maximum_weight_degree'] = max(work['maximum_weight_degree'],
                                        max((w.degree for w in weights), default=0))
    return engine.orbit_sums(size, pairings, weights, work, max_rounds=max_rounds, _backend=_Backend)


def marked_orbit_sum(size, pairings, weights, root, work=None, *, max_rounds=None):
    if type(root) is not int or not 1 <= root <= size:
        raise ValueError('root must lie in the integer interval')
    work = Counter() if work is None else work
    pairings, weights = list(pairings), list(weights)
    dimension = validate(size, pairings, weights)
    work['maximum_weight_degree'] = max(work['maximum_weight_degree'],
                                        max((w.degree for w in weights), default=0))
    marked = [Weight(w.lo, w.hi, w.polynomials + ((0,),)) for w in weights]
    marked.append(constant(root, root, (0,) * dimension + (1,)))
    marked = overlay(marked, 1, size, dimension + 1)
    work['input_pairings'] += len(pairings)
    pairings = engine._root_component(pairings, root)
    work['selected_pairings'] += len(pairings)
    result = engine.orbit_sums(size, pairings, marked, work, max_rounds=max_rounds,
                               _marker=True, _backend=_Backend)
    weight, point = marked_point(result['weights'])
    return weight.at(point)[:-1]

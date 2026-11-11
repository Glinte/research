"""Compile first returns to min(b,a,c)<64 from two-large Q faces.

At fixed mass a face is one-dimensional. Residues modulo 120 support the
native moduli 4 and 12 and every bulk drift divisor (8,12,20). The output
has affine endpoints and degree-at-most-three exact polynomial weights.
"""

from dataclasses import dataclass
from fractions import Fraction

from polynomial_interval_orbits import add as poly_add, multiply as poly_multiply, evaluate
from seven_boundary_bulk import BOUND, checked_bound, compiled_rules as bulk_rules, controllers
from seven_boundary_faces import families, compiled_rules as face_rules
from six_interval_counter import add, match, value


MODULUS = 120
WEIGHTS = ('clock', 'visits', 'returns')


def polynomial(source, images):
    result = (Fraction(0),)
    for monomial, coefficient in source.items():
        term = (coefficient,)
        for index in monomial:
            slope, offset = images[index]
            term = poly_multiply(term, (offset, slope))
        result = poly_add(result, term)
    return result


def add_weights(first, second):
    return tuple(poly_add(x, y) for x, y in zip(first, second))


def rule_image(point, piece):
    original = ((0, 1), point[0], (0, 1), point[1], point[2], (0, 1))
    endpoint = tuple(add(original[index] if index >= 0 else (0, 0), (0, offset))
                     for index, offset in (piece.tail[i] for i in (1, 3, 4)))
    weights = tuple(polynomial(getattr(piece, name), original) for name in WEIGHTS) + ((Fraction(1),),)
    return endpoint, weights


def bulk_rule(domain, point, bound):
    residues = tuple(value(x, domain[0]) % 4 for x in point)
    if any(slope % 4 for slope, _ in point):
        raise AssertionError('bulk residue varies within an interval')
    return bulk_rules(bound)[0][residues]


def split_bulk(domain, point, bound):
    return match(domain, tuple((x, bound, None) for x in point))


def prefix_exit(domain, point, weights, length, bound):
    """The full prefix guard has failed, so exit occurs within length steps."""
    for _ in range(length):
        point, increment = rule_image(point, bulk_rule(domain, point, bound))
        weights = add_weights(weights, increment)
        inside, outside = split_bulk(domain, point, bound)
        for part in outside:
            yield part, point, weights
        if inside is None:
            return
        domain = inside
    raise AssertionError('bulk prefix did not exit within its proved bound')


def bulk_exit(domain, point, weights, bound):
    residues = tuple(value(x, domain[0]) % 4 for x in point)
    program = controllers(bound)[residues]
    whole, partial = match(domain, tuple((x, low, None) for x, low in zip(point, program.guard)))
    for part in partial:
        yield from prefix_exit(part, point, weights, len(program.phases), bound)
    if whole is None:
        return
    if not any(program.shift):
        # A positive first-Q return from outside the bulk cannot enter a
        # closed all-bulk Q cycle: the first-Q map is a permutation.
        raise AssertionError('boundary input entered a closed bulk component')
    decreasing = next(i for i, delta in enumerate(program.shift) if delta < 0)
    divisor = -program.shift[decreasing]
    slope, offset = point[decreasing]
    if slope % divisor:
        raise AssertionError('chart modulus does not support the drift division')
    repeats = (slope // divisor, 1 + (offset-program.guard[decreasing]) // divisor)
    repetition_poly = (Fraction(repeats[1]), Fraction(repeats[0]))
    increment = tuple(poly_multiply(repetition_poly, polynomial(program.weights[name], point))
                      for name in WEIGHTS)
    increment += (poly_multiply(repetition_poly, (len(program.phases),)),)
    weights = add_weights(weights, increment)
    endpoint = tuple(add(x, (repeats[0]*delta, repeats[1]*delta))
                     for x, delta in zip(point, program.shift))
    inside, outside = split_bulk(whole, endpoint, bound)
    for part in outside:
        yield part, endpoint, weights
    if inside is not None:
        yield from prefix_exit(inside, endpoint, weights, len(program.phases), bound)


@dataclass(frozen=True)
class SectionPiece:
    domain: tuple
    endpoint: tuple
    weights: tuple

    def apply(self, parameter):
        if type(parameter) is not int or not self.domain[0] <= parameter <= self.domain[1]:
            raise ValueError('parameter outside section interval')
        point = tuple(value(x, parameter) for x in self.endpoint)
        counts = tuple(evaluate(p, parameter) for p in self.weights)
        if any(count.denominator != 1 for count in counts):
            raise AssertionError('nonintegral section-return weight')
        counts = tuple(int(count) for count in counts)
        return dict(endpoint=(1, 1, point[0], 1, point[1], point[2], 1),
                    elapsed=counts[0], terminal_visits=counts[1],
                    head_one_returns=counts[2], boundary_returns=counts[3])


def chart(mass, small_index, small, residue, *, bound=BOUND):
    checked_bound(bound)
    if (any(type(x) is not int for x in (mass, small_index, small, residue))
            or mass < 1 or small_index not in range(3) or not 0 <= small < bound
            or (small_index == 0 and small == 0) or not 0 <= residue < MODULUS):
        raise ValueError('invalid mass or boundary chart')
    large = [i for i in range(3) if i != small_index]
    lower = -((residue-bound)//MODULUS)
    upper = (mass-4-small-bound-residue)//MODULUS
    point = [(0, small)] * 3
    point[large[0]] = MODULUS, residue
    point[large[1]] = -MODULUS, mass-4-small-residue
    return (lower, upper), tuple(point)


def compile_chart(mass, small_index, small, residue, *, bound=BOUND):
    domain, point = chart(mass, small_index, small, residue, bound=bound)
    if domain[0] > domain[1]:
        return ()
    sources = families(bound)
    family = next(i for i, (index, low, high, _) in enumerate(sources)
                  if index == small_index and low <= small <= high)
    modulus = sources[family][3]
    residues = tuple(value(x, domain[0]) % modulus for x in point)
    original = ((0, 1), point[0], (0, 1), point[1], point[2], (0, 1))
    results = []
    for rule in face_rules(bound)[0][family, residues]:
        region, _ = match(domain, tuple((x, low, high) for x, (low, high) in zip(original, rule.box)))
        if region is None:
            continue
        endpoint, weights = rule_image(point, rule)
        inside, outside = split_bulk(region, endpoint, bound)
        results.extend(SectionPiece(part, endpoint, weights) for part in outside)
        if inside is not None:
            results.extend(SectionPiece(*item) for item in bulk_exit(inside, endpoint, weights, bound))
    results.sort(key=lambda piece: piece.domain)
    cursor = domain[0]
    for index, piece in enumerate(results):
        if piece.domain[0] != cursor:
            raise AssertionError('section-return source interval partition failed')
        cursor = piece.domain[1]+1
        if piece.domain[0] == piece.domain[1]:
            # A branch can fix an original coordinate before substitution.
            # Its formal slopes off that singleton need not preserve mass.
            piece = SectionPiece(piece.domain,
                                 tuple((0, value(x, piece.domain[0])) for x in piece.endpoint), piece.weights)
            results[index] = piece
        slopes = [x[0] for x in piece.endpoint]
        if any(slope not in (-MODULUS, 0, MODULUS) for slope in slopes) or sum(slopes):
            raise AssertionError('section endpoint is not an interval isometry')
        if not any(slopes) and piece.domain[0] != piece.domain[1]:
            raise AssertionError('first return collapsed a nontrivial source interval')
        if max(len(p) for p in piece.weights) > 4:
            raise AssertionError('section-return clock degree exceeded three')
    if cursor != domain[1]+1:
        raise AssertionError('incomplete section-return interval coverage')
    return tuple(results)

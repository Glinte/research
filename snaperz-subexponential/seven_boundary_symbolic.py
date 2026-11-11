"""Residue-domain symbolic boundary programs with sparse exact clock polynomials.

The source domain and target predicate are explicit. Unfinished branches
raise rather than supplying partial coverage. This module is a proof
constructor, not a claim that every source domain terminates under it.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations

from five_cell_certificate import match
from six_return_certificate import transition
from seven_boundary_reset_rules import expression, combine
from seven_channel_certificate import INITIAL, observations
from seven_boundary_three_transfer import checked_lower as checked_three_lower


def const(value):
    return {(): Fraction(value)} if value else {}


def add(*polynomials):
    result = Counter()
    for polynomial in polynomials:
        for monomial, coefficient in polynomial.items():
            result[monomial] += coefficient
    return {key: value for key, value in result.items() if value}


def scale(polynomial, coefficient):
    return {key: value * coefficient for key, value in polynomial.items() if value * coefficient}


def multiply(first, second):
    result = Counter()
    for left, a in first.items():
        for right, b in second.items():
            result[tuple(sorted(left + right))] += a * b
    return {key: value for key, value in result.items() if value}


def evaluate(polynomial, original):
    answer = Fraction(0)
    for monomial, coefficient in polynomial.items():
        for index in monomial:
            coefficient *= original[index]
        answer += coefficient
    if answer.denominator != 1:
        raise AssertionError('nonintegral native weight')
    return answer.numerator


def poly(box, value):
    index, offset = expression(box, value)
    return add(const(offset), {(index,): Fraction(1)} if index >= 0 else {})


def normalize(box, residues, modulus):
    if box is None:
        return None
    result = list(box)
    for index, residue in residues.items():
        low, high = result[index]
        low += (residue - low) % modulus
        if high is not None:
            high -= (high - residue) % modulus
            if low > high:
                return None
        result[index] = low, high
    return tuple(result)


def split(box, tests, residues, modulus):
    yes, no = match(box, tests)
    return normalize(yes, residues, modulus), [part for old in no
                                               if (part := normalize(old, residues, modulus)) is not None]


def value_residue(box, value, residues, divisor):
    index, offset = expression(box, value)
    return (offset + (residues[index] if index >= 0 else 0)) % divisor


@dataclass
class Piece:
    box: tuple
    tail: tuple
    clock: dict
    visits: dict
    returns: dict
    operations: int
    jumps: int
    modulus: int
    residues: tuple

    def apply(self, original):
        if len(original) != 6 or any(type(value) is not int for value in original):
            raise ValueError('six integer source coordinates required')
        if (any(original[index] % self.modulus != residue for index, residue in self.residues)
                or not all(low <= value and (high is None or value <= high)
                           for value, (low, high) in zip(original, self.box))):
            raise ValueError('point outside the piece box')
        endpoint = (1,) + tuple((original[index] if index >= 0 else 0) + offset
                                for index, offset in self.tail)
        return dict(endpoint=endpoint, elapsed=evaluate(self.clock, original),
                    terminal_visits=evaluate(self.visits, original), head_one_returns=evaluate(self.returns, original))


def verify_partition(initial, pieces, modulus):
    """Disjoint exact geometric coverage, including bounded residue boxes."""
    active = [i for i, (low, high) in enumerate(initial) if low != high]
    def mass(box):
        answer = Fraction(1)
        for index in active:
            origin = initial[index][0]
            low, high = box[index]
            if low < origin or (low-origin) % modulus or (high is not None and (high < low or (high-origin) % modulus)):
                raise AssertionError('invalid residue-box endpoint')
            lo, hi = (low-origin)//modulus, None if high is None else (high-origin)//modulus
            answer *= Fraction(1, 2**lo) - (Fraction(1, 2**(hi+1)) if hi is not None else 0)
        return answer
    for piece in pieces:
        for (low, high), (initial_low, initial_high) in zip(piece.box, initial):
            if low < initial_low or (initial_high is not None and (high is None or high > initial_high)):
                raise AssertionError('piece outside initial domain')
    for first, second in combinations(pieces, 2):
        if not any((hi is not None and hi < other_low) or (other_hi is not None and other_hi < low)
                   for (low, hi), (other_low, other_hi) in zip(first.box, second.box)):
            raise AssertionError('overlapping terminal pieces')
    if sum((mass(piece.box) for piece in pieces), Fraction(0)) != mass(initial):
        raise AssertionError('incomplete unbounded residue domain')


def compile_domain(initial, residues, *, modulus=12, target='Q', cap=1024, use_three=True, use_outer=False,
                   thin_lower=8, three_lower=12, extra_transfers=False):
    checked_three_lower(three_lower)
    if type(extra_transfers) is not bool:
        raise ValueError('extra_transfers must be boolean')
    if modulus % 4 or ((use_three or extra_transfers) and modulus % 3):
        raise ValueError('modulus must support all enabled arithmetic divisions')
    if extra_transfers and modulus % 36:
        raise ValueError('extra transfers require a modulus divisible by 36')
    if target not in ('Q', 'F9'):
        raise ValueError('unknown target predicate')
    if type(thin_lower) is not int or thin_lower not in (2, 8):
        raise ValueError('thin transfer lower bound must be 2 or 8')
    initial = normalize(initial, residues, modulus)
    if initial is None:
        return (), {}
    mass8 = add(*(poly(initial, (i, 0)) for i in range(6)), const(9))
    pending = [(initial, INITIAL, {}, {}, {}, 0, 0)]
    pieces, work = [], Counter()
    kinds = [('wide', 2, 2), ('wide', 6, None), ('thin', 3, 3), ('thin', 4, None)]
    if use_outer:
        kinds.insert(0, ('outer', 9, 9))
    if use_three:
        kinds.append(('three', 7, None))
    if extra_transfers:
        kinds.extend((('four2', 2, None), ('four3', 2, None), ('six', 9, None),
                      ('front1', 9, None), ('front2', 9, None)))
    while pending:
        box, state, clock, visits, returns, depth, jumps = pending.pop()
        work['symbolic_pre_states'] += 1
        state = tuple(expression(box, value) for value in state)
        if target == 'F9' and match(box, ((state[0], 1, 1), (state[2], 1, 1), (state[5], 1, 1)))[0] is not None:
            yes, _ = split(box, ((state[0], 1, 1), (state[2], 1, 1), (state[5], 1, 1)), residues, modulus)
            if yes is not None:
                raise AssertionError('Q encountered during a claimed Q-free F9 passage')
        if depth:
            tests = ((state[0], 1, 1), (state[2], 1, 1),
                     (state[5], 1, 1) if target == 'Q' else (state[1], 9, 9))
            hit, rest = split(box, tests, residues, modulus)
            if hit is not None:
                pieces.append(Piece(hit, state, clock, visits, returns, depth, jumps,
                                    modulus, tuple(sorted(residues.items()))))
                work['maximum_operations'] = max(work['maximum_operations'], depth)
                work['maximum_jumps'] = max(work['maximum_jumps'], jumps)
        else:
            rest = [box]
        if depth >= cap and rest:
            raise AssertionError(('unclassified residue domain', rest[0], state, depth))
        for kind, low_b, high_b in kinds:
            following = []
            if kind == 'outer':
                tests = ((state[0], 1, 1), (state[1], 9, 9), (state[2], 1, 1),
                         (state[3], 17, None), (state[4], 14, None), (state[5], 27, None))
            elif kind == 'three':
                tests = ((state[0], 1, 1), (state[1], 7, None), (state[2], 2, 2),
                         (state[3], 2, 2), (state[4], 10, None), (state[5], three_lower, None))
            elif kind in ('four2', 'four3'):
                a = int(kind[-1])
                tests = ((state[0], 1, 1), (state[1], 2, None), (state[2], 1, 1),
                         (state[3], a, a), (state[4], 1, 1), (state[5], 4, None))
            elif kind == 'six':
                tests = ((state[0], 1, 1), (state[1], 9, None), (state[2], 3, 3),
                         (state[3], 3, None), (state[4], 1, 1), (state[5], 0, 0))
            elif kind in ('front1', 'front2'):
                middle, shift = (1, 9) if kind == 'front1' else (2, 6)
                tests = ((state[0], 9, None), (state[1], 0, 0), (state[2], middle, middle),
                         (state[3], 3, 3), (state[4], 1, 1), (state[5], shift+4, None))
            else:
                tests = ((state[0], 1, 1), (state[2], 1, 1), (state[1], low_b, high_b),
                         (state[3], 2 if kind == 'wide' else thin_lower, None),
                         (state[4], 4 if kind == 'wide' else 2, None if kind == 'wide' else 2),
                         (state[5], 4 if kind == 'wide' else 2, None))
            for domain in rest:
                yes, no = split(domain, tests, residues, modulus)
                following.extend(no)
                if yes is None:
                    continue
                if kind == 'outer' and any(value_residue(yes, state[i], residues, 4) != r
                                            for i, r in ((3, 1), (4, 2), (5, 3))):
                    following.append(yes)
                    continue
                work[kind+'_jump_domains'] += 1
                tail = [expression(yes, value) for value in state]
                lap_clock = mass8
                if kind == 'outer':
                    repeats = scale(add(poly(yes, tail[5]), const(-23)), Fraction(1, 4))
                    lap_clock = scale(add(multiply(mass8, mass8), const(4)), Fraction(1, 2))
                    added_visits = multiply(repeats, scale(mass8, Fraction(5, 2)))
                    added_returns = multiply(repeats, add(scale(mass8, 4), const(-12)))
                    tail[4] = combine(yes, tail[4], tail[5], -23)
                    tail[5] = (-1, 23)
                elif kind in ('four2', 'four3'):
                    residue = value_residue(yes, tail[5], residues, 4)
                    repeats = scale(add(poly(yes, tail[5]), const(-residue)), Fraction(1, 4))
                    lap_clock = add(mass8, const(-2))
                    added_visits = add(scale(repeats, 2*int(kind[-1])-1), const(-int(residue <= 1)))
                    added_returns = scale(repeats, 6)
                    tail[1] = combine(yes, tail[1], tail[5], -residue)
                    tail[5] = (-1, residue)
                elif kind == 'six':
                    residue = 3+(value_residue(yes, tail[1], residues, 6)-3) % 6
                    repeats = scale(add(poly(yes, tail[1]), const(-residue)), Fraction(1, 6))
                    lap_clock = add(scale(mass8, 3), const(4))
                    added_visits, added_returns = scale(repeats, 13), scale(repeats, 18)
                    tail[3] = combine(yes, tail[3], tail[1], -residue)
                    tail[1] = (-1, residue)
                elif kind in ('front1', 'front2'):
                    shift, multiple, correction, observed = (9, 4, -3, 17) if kind == 'front1' else (6, 3, -2, 15)
                    residue = 4+(value_residue(yes, tail[5], residues, shift)-4) % shift
                    repeats = scale(add(poly(yes, tail[5]), const(-residue)), Fraction(1, shift))
                    lap_clock = add(scale(mass8, multiple), const(correction))
                    added_visits, added_returns = scale(repeats, observed), scale(repeats, 6*multiple)
                    tail[0] = combine(yes, tail[0], tail[5], -residue)
                    tail[5] = (-1, residue)
                elif kind == 'wide':
                    residue = value_residue(yes, tail[-1], residues, 4)
                    repeats = scale(add(poly(yes, tail[-1]), const(-residue)), Fraction(1, 4))
                    added_visits = add(scale(repeats, 5), const(-int(residue <= 1)))
                    added_returns = scale(repeats, 8)
                    tail[1] = combine(yes, tail[1], tail[-1], -residue)
                    tail[-1] = (-1, residue)
                elif kind == 'thin':
                    repeats = add(poly(yes, tail[-1]), const(-1))
                    added_visits = add(scale(repeats, 8), const(int(low_b == 3)-1))
                    added_returns = scale(repeats, 6)
                    tail[1] = combine(yes, tail[1], tail[-1], -1)
                    tail[-1] = (-1, 1)
                else:
                    residue = 7 + (value_residue(yes, tail[4], residues, 3)-7) % 3
                    repeats = scale(add(poly(yes, tail[4]), const(-residue)), Fraction(1, 3))
                    added_visits, added_returns = scale(repeats, 15), scale(repeats, 16)
                    lap_clock = add(scale(mass8, 2), const(5))
                    tail[1] = combine(yes, tail[1], tail[4], -residue)
                    tail[4] = (-1, residue)
                pending.append((yes, tuple(tail), add(clock, multiply(repeats, lap_clock)),
                                add(visits, added_visits), add(returns, added_returns), depth+1, jumps+1))
            rest = following
        for domain in rest:
            for observed, added in observations(domain, state):
                observed = normalize(observed, residues, modulus)
                if observed is None:
                    continue
                for part, endpoint in transition(observed, state):
                    part = normalize(part, residues, modulus)
                    if part is not None:
                        pending.append((part, endpoint, add(clock, poly(part, state[0]), const(1)),
                                        add(visits, const(added)), add(returns, const(1)), depth+1, jumps))
    verify_partition(initial, pieces, modulus)
    return tuple(pieces), dict(work)

"""Exact first returns to H(a,c,d)=(1,1,1,1,a,c,d), on all of N^3.

The finite symbolic partition retains endpoint, ordinary clock, terminal
observations and head-one return count. No Q visit occurs between H visits.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache

from five_cell_certificate import match
from six_return_certificate import transition
from seven_boundary_symbolic import Piece, verify_partition
from seven_channel_certificate import INITIAL, clock_add, normalize_clock, observations


INITIAL_BOX = ((1, 1),)*3+((0, None),)*3


def checked_point(point):
    if len(point) != 3 or any(type(x) is not int or x < 0 for x in point):
        raise ValueError('three nonnegative integer suffix coordinates required')
    return tuple(point)


def physical(point):
    return (1, 1, 1, 1)+tuple(point)


@lru_cache(maxsize=1)
def compiled_returns():
    pending = [(INITIAL_BOX, INITIAL, (0,)*7, 0, 0)]
    pieces, work = [], Counter()
    while pending:
        box, state, clock, visits, depth = pending.pop()
        if depth:
            hit, rest = match(box, tuple((state[i], 1, 1) for i in range(3)))
            if hit is not None:
                expected_depth = 2 if hit[3] == (0, 0) else 4
                if depth != expected_depth or (depth == 4 and hit[3][0] < 1):
                    raise AssertionError('false two-or-four return classification')
                coefficients = normalize_clock(clock, hit)
                polynomial = {(): Fraction(coefficients[-1])}
                polynomial.update({(i,): Fraction(c) for i, c in enumerate(coefficients[:-1]) if c})
                pieces.append(Piece(hit, state, polynomial, {(): Fraction(visits)},
                                    {(): Fraction(depth)}, depth, 0, 1, ()))
        else:
            rest = [box]
        for domain in rest:
            if depth and match(domain, ((state[0], 1, 1), (state[2], 1, 1), (state[5], 1, 1)))[0] is not None:
                raise AssertionError('Q encountered outside the four-one prefix section')
            if depth >= 4:
                raise AssertionError('unclassified prefix-return domain')
            work['symbolic_pre_states'] += 1
            for observed, added in observations(domain, state):
                for part, endpoint in transition(observed, state):
                    pending.append((part, endpoint, clock_add(clock, state[0]), visits+added, depth+1))
    verify_partition(INITIAL_BOX, pieces, 1)
    work['return_pieces'] = len(pieces)
    work['maximum_head_returns'] = max(piece.operations for piece in pieces)
    return tuple(pieces), dict(work)


def first_return(a, c, d):
    point = checked_point((a, c, d))
    original = (1, 1, 1)+point
    matches = [piece for piece in compiled_returns()[0]
               if all(low <= x and (high is None or x <= high)
                      for x, (low, high) in zip(original, piece.box))]
    if len(matches) != 1:
        raise AssertionError('prefix-return partition does not select one rule')
    return matches[0].apply(original)

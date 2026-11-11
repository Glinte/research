"""Positive first-Q returns for the separated family Q(1,0,c).

A permanent zero separates the six-cycle of (1,1,1,1) from (c,1).
The resulting least-common-multiple clock is affine on residue rays.
See seven-boundary-corner-transfers.md for the all-c separation proof.
"""

from fractions import Fraction
from functools import lru_cache
from math import gcd

from snaperz import sweep
from seven_boundary_symbolic import Piece, normalize, verify_partition
from seven_channel_certificate import INITIAL


PREFIX_CYCLE = ((1, 1, 1, 1), (2, 0, 2, 0), (1, 3, 0, 0),
                (4, 0, 0, 0), (3, 1, 0, 0), (2, 1, 1, 0))


@lru_cache(maxsize=1)
def verify_prefix():
    if len(set(PREFIX_CYCLE)) != 6:
        raise AssertionError('prefix cycle is not primitive')
    for i, state in enumerate(PREFIX_CYCLE):
        if sweep(state) != PREFIX_CYCLE[(i+1) % 6] or state[-1] > 1:
            raise AssertionError('prefix cycle or permanent separator failed')
    if sum(state[0] == 1 for state in PREFIX_CYCLE) != 2:
        raise AssertionError('prefix head-one count')
    if [state for state in PREFIX_CYCLE if state[0] == state[1] == state[3] == 1] != [PREFIX_CYCLE[0]]:
        raise AssertionError('Q requires the initial prefix phase')
    return dict(prefix_period=6, prefix_head_one_visits=2, prefix_Q_phases=1)


def compile_separated(initial, residues, modulus):
    """One exact return piece; c may be fixed or vary on a residue ray."""
    if (len(initial) != 6 or initial[:4] != ((1, 1),)*3+((0, 0),)
            or initial[5] != (1, 1) or initial[4][0] < 0):
        raise ValueError('the Q(1,0,c), c>=0, source family is required')
    if type(modulus) is not int or modulus < 1 or modulus % 6:
        raise ValueError('a positive modulus divisible by six is required')
    if initial[4][0] != initial[4][1] and 4 not in residues:
        raise ValueError('a c residue is required on a non-singleton domain')
    verify_prefix()
    box = normalize(initial, residues, modulus)
    if box is None:
        raise ValueError('empty separated source domain')
    divisor = gcd(6, box[4][0]+1)
    clock = {(): Fraction(6, divisor), (4,): Fraction(6, divisor)}
    visits = {(): Fraction(6, divisor)}
    returns = {(): Fraction(2, divisor), (4,): Fraction(2, divisor)}
    piece = Piece(box, INITIAL, clock, visits, returns, 1, 1, modulus, tuple(sorted(residues.items())))
    verify_partition(box, (piece,), modulus)
    return (piece,), dict(separated_block_rules=1, maximum_operations=1, maximum_jumps=1)

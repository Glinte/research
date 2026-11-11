"""Global sweep parities and local-gate cycle inventory, without orbit search."""

from math import comb
from snaperz import catalan_number


def _width(n):
    if type(n) is not int or n < 1:
        raise ValueError('a positive integer width is required')


def _power_two(n):
    return n > 0 and n & (n-1) == 0


def sweep_sign(n):
    _width(n)
    return -1 if n > 1 and _power_two(n) else 1


def cycle_parities(n):
    _width(n)
    return dict(all_cycles=int(_power_two(n) or _power_two(n+1)),
                even_length_cycles=int(n > 1 and _power_two(n)),
                odd_terminal_count_cycles=int(_power_two(n)))


def terminal_signed_determinant(n):
    _width(n)
    return -1 if n == 1 else 1


def local_gate_inventory(n):
    """Sum the gate inventories over all n-1 positions.

    Positive cycles include singleton (1,0) cycles. Zero-left fixed
    points are kept separate. This is not the cycle inventory of A_n.
    """
    _width(n)
    if n == 1:
        return dict(zero_left_fixed=0, positive_cycles={}, gate_state_pairs=0)
    m, lower = n-1, catalan_number(n-1)
    positive = {1:comb(2*m-1,m-1)-lower}
    positive.update({length:comb(2*m-length,m-1) for length in range(2,n+1)})
    return dict(zero_left_fixed=m*(catalan_number(n)-2*lower),
                positive_cycles=positive, gate_state_pairs=m*catalan_number(n))

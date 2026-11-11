"""Binary-width global cycle and weight parities for F_(d,q)=P^d A^q E.

These aggregate bits do not identify the canonical cycle or its period.
For negative parameters the head+d+q weight is formal, not a pulse clock.
"""

from snaperz import catalan_number


def _validate(n, d, q):
    if type(n) is not int or n < 1 or type(d) is not int or type(q) is not int:
        raise ValueError('positive integer width and integer parameters required')


def _power_two(n):
    return n > 0 and n & (n - 1) == 0


def family_cycle_parities(n, d, q):
    """O(input bit length) work, with no Catalan numbers or orbit traversal.

    The permutation sign is (-1)^(number of even-step cycles). The other
    determinant signs each transition by (-1)^(head+d+q).
    """
    _validate(n, d, q)
    if n == 1:
        all_cycles, even_cycles, odd_weight_cycles = 1, 0, (1 + d + q) & 1
    else:
        alpha, beta, gamma = map(int, (_power_two(n), _power_two(n + 1), _power_two(n + 2)))
        all_cycles = (q * alpha + d * beta + gamma) & 1
        even_cycles = (q * alpha + (d + 1) * beta + gamma) & 1
        odd_weight_cycles = (gamma + (d + q - 1) * beta) & 1
    return dict(all_cycles_mod2=all_cycles, even_step_cycles_mod2=even_cycles,
                odd_weight_cycles_mod2=odd_weight_cycles,
                permutation_sign=1 - 2 * even_cycles,
                weight_signed_determinant=1 - 2 * ((even_cycles + odd_weight_cycles) & 1))


def total_family_weight(n, d, q):
    """Sum of head+d+q over the whole Catalan domain, not a single cycle.

    Unlike the bit queries, this constructs O(n)-bit Catalan numbers.
    """
    _validate(n, d, q)
    return catalan_number(n + 1) + (d + q - 1) * catalan_number(n)

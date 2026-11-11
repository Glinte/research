"""Arithmetic certificates for the full/tail sweep group.

The operators support arbitrary words on the whole Catalan domain.
These certificates do not evaluate the canonical period.
"""

from math import comb, lcm

from gate_group import gate_power, is_prime, validate_state
from snaperz import catalan_number, sweep


def tail_sweep(state):
    """Omit gate zero; this is not the stopped sweep."""
    state = validate_state(state)
    return (state[0],) + sweep(state[1:])


def first_gate_fibre(state):
    state = validate_state(state)
    if len(state) < 2:
        raise ValueError('at least two coordinates required')
    return (state[0] + state[1] - 1,) + state[2:]


def leading_one_lift(state):
    return (1,) + validate_state(state)


def zero_second_lift(state):
    state = validate_state(state)
    return (state[0] + 1, 0) + state[1:]


def block_witness(width, divisor):
    """Witness that a proper first-gate block period cannot divide width.

    P^(divisor-1) g0^divisor R is the returned state. This constructor
    uses the root-expansion formula; its audit replays that word literally.
    """
    if (type(width) is not int or type(divisor) is not int
            or not 1 < divisor < width or width % divisor):
        raise ValueError('a proper divisor greater than one is required')
    state = (width - divisor,) + (1,) * divisor + (0,) * (width - divisor - 1)
    return dict(width=width, proposed_block_period=divisor,
                first_gate_exponent=divisor, tail_sweeps=divisor - 1,
                state=state, first_gate_cycle_length=width - divisor + 1)


def prime_support_certificate(width):
    """A finite, exact sufficient certificate for Alt(C_width) containment.

    If the sufficient tests fail, dimension bounds are None. The eventual
    all-width result is analytic, not extrapolated from this function.
    """
    if type(width) is not int or not 5 <= width <= 4096:
        raise ValueError('audit width between five and 4096 required')
    prime = next(p for p in range(width, 1, -1) if is_prime(p))
    assert 2 * prime > width
    gap = width - prime
    common = lcm(*(i for i in range(1, width + 1) if i != prime))
    exponent = common * pow(common, -1, prime)
    witness = (prime, 0) + (1,) * gap + (0,) * (prime - 2)
    validate_state(witness)
    assert gate_power(witness, 0, exponent) != witness
    support_bound = prime * comb(width + gap - 3, gap)
    degree = catalan_number(width)
    sufficient = (2 * support_bound + 1) ** 2 <= degree
    jordan = prime == width
    certified = jordan or sufficient
    return dict(
        width=width, catalan_states=degree, prime=prime, prime_gap=gap,
        first_gate_exponent=exponent, exponent_bits=exponent.bit_length(),
        moved_state_witness=witness, support_upper_bound=support_bound,
        minimum_degree_criterion=sufficient, jordan_prime_width_criterion=jordan,
        alternating_containment_certified=certified,
        linear_dimension_at_least=degree - 1 if certified else None,
        affine_dimension_at_least=degree - 2 if certified else None,
        canonical_orbit_sweeps=0,
        scope='one shared nonconstant encoding for full and tail sweeps on all Catalan states',
    )

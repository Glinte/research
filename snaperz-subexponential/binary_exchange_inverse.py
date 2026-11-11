"""Inverse exchange with cost polynomial in width and binary mass."""

from collections import Counter

from arithmetic_return_family import inverse_sweep


def positive_word(state):
    x = tuple(state)
    if (not x or any(type(a) is not int or a < 0 for a in x)
            or x[0] == 0):
        raise ValueError('a nonnegative integer word with positive head is required')
    return x


def inverse_exchange(state, work=None):
    """Exact E^-1 using at most N-1 inverse injections, plus one subtraction.

    E(a,z)=J^a(0,z). If x has a zero, its first zero index is a. Otherwise
    a=x[-1]+N-1; remove x[-1] saturated inverse injections in bulk.
    The exact charged gate count is (N-1)*min(a,N-1).
    """
    x = positive_word(state)
    work = Counter() if work is None else work
    first = next((i for i, a in enumerate(x) if a == 0), None)
    work['inverse_exchange_calls'] += 1
    if first is None:
        omitted = x[-1]
        count = omitted + len(x) - 1
        x = x[:-1] + (0,)
        explicit = len(x) - 1
        work['arithmetic_tail_subtractions'] += 1
        work['omitted_inverse_injections'] += omitted
    else:
        count = explicit = first
    for _ in range(explicit):
        x = inverse_sweep(x)
        x = (x[0] - 1,) + x[1:]
    work['inverse_injection_sweeps'] += explicit
    work['inverse_exchange_gates'] += explicit * (len(x) - 1)
    if x[0] != 0:
        raise AssertionError('inverse injection did not reach the cleared head')
    return (count,) + x[1:]

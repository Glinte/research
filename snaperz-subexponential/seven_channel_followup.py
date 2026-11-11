"""Exact first section returns following every endpoint of the cubic channel."""


def _check(q, b, e):
    if any(type(x) is not int for x in (q, b, e)) or q < 5 or b < 12 or not 2 <= e <= 6:
        raise ValueError('integers q>=5, b>=12, 2<=e<=6 required')


def endpoint_return(q, b, e):
    """First S return from Z=(1,1,b,4q,3,4,e)."""
    _check(q, b, e)
    if e <= 4:
        return dict(endpoint=(1, b, 0, 4 * q - 1, 3, 4, e + 2), elapsed=2,
                    terminal_visits=0, head_one_returns=1)
    mass = b + 4 * q + e + 9
    return dict(endpoint=(1, 1, b, 4, 3, 4 * q, e), elapsed=(q - 1) * (mass + 12),
                terminal_visits=5 * (q - 1), head_one_returns=8 * (q - 1))


def intermediate_return(q, b, e):
    """First S return from Q=(1,b,0,4q-1,3,4,e+2), for 2<=e<=4."""
    _check(q, b, e)
    if e > 4:
        raise ValueError('this intermediate source belongs to S only for e<=4')
    mass = b + 4 * q + e + 9
    return dict(endpoint=(1, 1, b, 4, 3, 4 * q, e),
                elapsed=(q - 1) * (mass + 12) - 2,
                terminal_visits=5 * (q - 1), head_one_returns=8 * q - 9)

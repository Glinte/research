"""Exact primitive periods for two unbounded seven-cell boundary families.

These are arbitrary-mass fixed-width cycles, not a canonical growing-width counter.
"""


def _integers(*values):
    if any(type(value) is not int for value in values):
        raise ValueError('integer parameters required')


def boundary_state(q, a, c):
    _integers(q, a, c)
    if q < 5 or a < 2 or c < 4:
        raise ValueError('q>=5, a>=2, c>=4 required')
    return (1, 1, 4 * q - 2, 1, a, c, 1)


def boundary_return(q, a, c):
    """Positive first return to Q={(1,1,b,1,a,c,1)} on three proved guards."""
    source = boundary_state(q, a, c)
    if a >= 7:
        target_a, target_c, extra = a - 5, c + 5, 0
    elif a == 2 and c >= 5:
        target_a, target_c, extra = c - 3, 5, 1
    elif a == 3:
        target_a, target_c, extra = c - 1, 4, 1
    else:
        raise ValueError('boundary return requires a>=7, a=3, or a=2 and c>=5')
    mass = sum(source)
    return dict(endpoint=boundary_state(q, target_a, target_c),
                elapsed=q * (mass + 12) + 5, terminal_visits=5 * q + extra,
                head_one_returns=8 * q + 2)


def boundary_cycle(q, s, branch=3):
    """Primitive cycle rooted at K(q,branch,7-branch+5s), branch in {2,3}."""
    _integers(q, s, branch)
    if q < 5 or s < 0 or branch not in (2, 3):
        raise ValueError('q>=5, s>=0, and branch 2 or 3 required')
    source = boundary_state(q, branch, 7 - branch + 5 * s)
    mass, laps = sum(source), s + 1
    return dict(source=source, mass=mass, period=laps * (q * (mass + 12) + 5),
                terminal_visits=5 * q * laps + 1, head_one_returns=laps * (8 * q + 2),
                boundary_returns=laps)


def follow_to_boundary(q, b, e):
    """First Q entrance from W=(1,1,b,4,3,4q,e)."""
    _integers(q, b, e)
    if q < 5 or b < 12 or not 2 <= e <= 6:
        raise ValueError('q>=5, b>=12, and 2<=e<=6 required')
    mass = b + 4 * q + e + 9
    return dict(endpoint=boundary_state(q, e, b + 7),
                elapsed=b + 4 * q + 13 + (q - 1) * (mass + 8),
                terminal_visits=5 * q - 4, head_one_returns=8 * q - 2)


def count_channel_cycle(q, a):
    """Primitive period and visits for Y=(1,2,0,2,4q,a,4), a>=20 divisible by 5."""
    _integers(q, a)
    if q < 5 or a < 20 or a % 5:
        raise ValueError('q>=5 and a positive multiple of 5 at least 20 required')
    result = boundary_cycle(q, a // 5, 3)
    result['boundary_root'] = result['source']
    result['source'] = (1, 2, 0, 2, 4 * q, a, 4)
    return result

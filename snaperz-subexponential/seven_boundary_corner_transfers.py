"""Four Q-avoiding arithmetic passages found in unfinished corner rays."""

from functools import lru_cache

from seven_boundary_certificate import certify


@lru_cache(maxsize=1)
def verify_certificates():
    proofs = []
    for a in (2, 3):
        for low, high in ((4, 5), (6, None)):
            proofs.append(certify(dict(
                kind=f'four-unit-A{a}-d{low}',
                box=((1, 1), (2, None), (1, 1), (a, a), (1, 1), (low, high)), steps=6,
                target=((-1, 1), (1, 4), (-1, 1), (-1, a), (-1, 1), (5, -4)),
                clock=(1, 1, 1, 1, 1, 1, 7), visits=2*a-1-int(low == 4), starts_on_boundary=False)))
    proofs.append(certify(dict(
        kind='six-unit', box=((1, 1), (9, None), (3, 3), (3, None), (1, 1), (0, 0)), steps=18,
        target=((-1, 1), (1, -6), (-1, 3), (3, 6), (-1, 1), (-1, 0)),
        clock=(3, 3, 3, 3, 3, 3, 31), visits=13, starts_on_boundary=False)))
    for kind, steps, shift, multiple, constant, visits in ((1, 24, 9, 4, 33, 17), (2, 18, 6, 3, 25, 15)):
        proofs.append(certify(dict(
            kind=f'front-{kind}', box=((9, None), (0, 0), (kind, kind), (3, 3), (1, 1), (shift+4, None)),
            steps=steps, target=((0, shift), (-1, 0), (-1, kind), (-1, 3), (-1, 1), (5, -shift)),
            clock=(multiple,)*6+(constant,), visits=visits, starts_on_boundary=False)))
    return tuple(proofs)


def four_unit_transfer(u, a, d):
    """Sum six-return passages from (1,1,u,1,a,1,d), a in {2,3}."""
    if any(type(x) is not int for x in (u, a, d)) or u < 2 or a not in (2, 3) or d < 4:
        raise ValueError('integer u>=2, a in {2,3}, d>=4 required')
    repeats, residue = divmod(d, 4)
    mass = u+a+d+4
    return dict(endpoint=(1, 1, u+4*repeats, 1, a, 1, residue), elapsed=repeats*(mass+6),
                terminal_visits=(2*a-1)*repeats-int(residue <= 1), head_one_returns=6*repeats)


def six_unit_transfer(u, a):
    """Sum eighteen-return passages from (1,1,u,3,a,1,0)."""
    if any(type(x) is not int for x in (u, a)) or u < 9 or a < 3:
        raise ValueError('integer u>=9, a>=3 required')
    repeats = (u-3)//6
    mass = u+a+6
    return dict(endpoint=(1, 1, u-6*repeats, 3, a+6*repeats, 1, 0), elapsed=repeats*(3*mass+28),
                terminal_visits=13*repeats, head_one_returns=18*repeats)


def front_transfer(u, d, kind):
    """Sum the passages from (1,u,0,kind,3,1,d), kind in {1,2}."""
    if any(type(x) is not int for x in (u, d, kind)) or kind not in (1, 2):
        raise ValueError('integer parameters and kind in {1,2} required')
    shift, multiple, constant, visits = {1: (9, 4, 29, 17), 2: (6, 3, 22, 15)}[kind]
    if u < 9 or d < shift+4:
        raise ValueError('u>=9 and d>=13 (kind 1) or d>=10 (kind 2) required')
    repeats = (d-4)//shift
    mass = u+d+kind+5
    return dict(endpoint=(1, u+shift*repeats, 0, kind, 3, 1, d-shift*repeats),
                elapsed=repeats*(multiple*mass+constant), terminal_visits=visits*repeats,
                head_one_returns=6*multiple*repeats)

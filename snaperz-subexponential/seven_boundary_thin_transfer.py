"""Extend the Q-free six-return thin drift from A>=8 to A>=2."""

from functools import lru_cache

from seven_boundary_certificate import certify


def specifications():
    for u in ((3, 3), (4, None)):
        for d in ((2, 2), (3, None)):
            yield dict(kind=f'thin:A2plus:u{u[0]}:d{d[0]}',
                       box=((1, 1), u, (1, 1), (2, None), (2, 2), d), steps=6,
                       target=((-1, 1), (1, 1), (-1, 1), (3, 0), (-1, 2), (5, -1)),
                       clock=(1, 1, 1, 1, 1, 1, 9),
                       visits=8 + int(u[0] == 3) - int(d[0] == 2), starts_on_boundary=False)


@lru_cache(maxsize=1)
def certificate():
    return tuple(certify(spec) for spec in specifications())


def transfer(u, a, d):
    if any(type(v) is not int for v in (u, a, d)) or u < 3 or a < 2 or d < 2:
        raise ValueError('integers u>=3, a>=2, d>=2 required')
    repeats, mass = d-1, u+a+d+5
    return dict(endpoint=(1, 1, u+repeats, 1, a, 2, 1), elapsed=repeats*(mass+8),
                terminal_visits=8*repeats+int(u == 3)-1, head_one_returns=6*repeats)


if __name__ == '__main__':
    import json
    print(json.dumps(certificate(), indent=2))

"""A Q-free three-unit transfer for the next boundary-return construction."""

from seven_boundary_certificate import certify


def checked_lower(lower):
    if type(lower) is not int or lower not in (0, 12):
        raise ValueError('certified three-transfer lower bound must be 0 or 12')
    return lower


def verify_certificate(*, c_lower=12):
    checked_lower(c_lower)
    return certify(dict(kind='transfer_three',
                        box=((1, 1), (7, None), (2, 2), (2, 2), (10, None), (c_lower, None)), steps=16,
                        target=((-1, 1), (1, 3), (-1, 2), (-1, 2), (4, -3), (5, 0)),
                        clock=(2, 2, 2, 2, 2, 2, 23), visits=15, starts_on_boundary=False))


def transfer(u, a, c, *, c_lower=12):
    """Advance (1,1,u,2,2,a,c) until this repeated transfer leaves a in {7,8,9}.

    The entire passage, including its endpoint, avoids the broad boundary Q.
    No claim of full return coverage or a complete-period computation is made.
    """
    checked_lower(c_lower)
    if any(type(value) is not int for value in (u, a, c)) or u < 7 or a < 10 or c < c_lower:
        raise ValueError(f'integers u>=7, a>=10, c>={c_lower} required')
    repetitions = (a - 7) // 3
    mass = u + a + c + 6
    return dict(endpoint=(1, 1, u + 3*repetitions, 2, 2, a - 3*repetitions, c),
                elapsed=repetitions * (2*mass + 21), terminal_visits=15*repetitions,
                head_one_returns=16*repetitions)


if __name__ == '__main__':
    import json
    print(json.dumps(verify_certificate(), indent=2))

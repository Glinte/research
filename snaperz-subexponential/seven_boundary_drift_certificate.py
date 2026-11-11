"""The wide and thin arithmetic drifts used by the boundary return compiler."""

from seven_boundary_certificate import certify, specifications


def drift_specifications():
    yield from (spec for spec in specifications() if spec['kind'].startswith('drift:'))
    for b in ((2, 2), (6, None)):
        yield dict(kind=f'wide:b{b[0]}:d4',
                   box=((1, 1), b, (1, 1), (2, None), (4, None), (4, 4)), steps=8,
                   target=((-1, 1), (1, 4), (-1, 1), (3, 0), (4, 0), (5, -4)),
                   clock=(1, 1, 1, 1, 1, 1, 9), visits=4, starts_on_boundary=False)
    for b in ((3, 3), (4, None)):
        for d in ((2, 2), (3, None)):
            yield dict(kind=f'thin:b{b[0]}:d{d[0]}',
                       box=((1, 1), b, (1, 1), (8, None), (2, 2), d), steps=6,
                       target=((-1, 1), (1, 1), (-1, 1), (3, 0), (-1, 2), (5, -1)),
                       clock=(1, 1, 1, 1, 1, 1, 9),
                       visits=8 + int(b[0] == 3) - int(d[0] == 2), starts_on_boundary=False)


def verify_drifts():
    return [certify(spec) for spec in drift_specifications()]


if __name__ == '__main__':
    import json
    print(json.dumps(verify_drifts(), indent=2))

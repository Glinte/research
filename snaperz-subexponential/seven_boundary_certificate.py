"""Unbounded identities and first-boundary-return checks for closed seven-cell cycles."""

from five_cell_certificate import equal, match
from six_return_certificate import transition
from seven_channel_certificate import INITIAL, clock_add, normalize_clock, observations


def specifications():
    # All states below are six-cell tails above the physical head one.
    for b in ((2, 2), (6, None)):
        for d in ((5, 5), (6, None)):
            yield dict(kind=f'drift:b{b[0]}:d{d[0]}',
                       box=((1, 1), b, (1, 1), (2, None), (4, None), d), steps=8,
                       target=((-1, 1), (1, 4), (-1, 1), (3, 0), (4, 0), (5, -4)),
                       clock=(1, 1, 1, 1, 1, 1, 9), visits=4 if d[0] == 5 else 5,
                       starts_on_boundary=False)
    for kind, a, c, target_a, target_c, visits in (
            ('decrement', (7, None), (4, None), (3, -5), (4, 5), 6),
            ('reset2', (2, 2), (5, None), (4, -3), (-1, 5), 7),
            ('reset3', (3, 3), (4, None), (4, -1), (-1, 4), 7)):
        yield dict(kind=kind, box=((1, 1), (18, None), (1, 1), a, c, (1, 1)), steps=10,
                   target=((-1, 1), (-1, 2), (-1, 1), target_a, target_c, (1, -1)),
                   clock=(0, 2, 0, 1, 1, 0, 19), visits=visits,
                   starts_on_boundary=True)
    yield dict(kind='from_W',
               box=((1, 1), (12, None), (4, 4), (3, 3), (20, None), (2, 6)), steps=6,
               target=((-1, 1), (-1, 2), (-1, 1), (5, 0), (1, 7), (4, -3)),
               clock=(0, 1, 0, 0, 1, 0, 13), visits=2, starts_on_boundary=False)


def on_boundary(box, state):
    """The broad marker Q: physical (1,1,b,1,a,c,1), without extra guards."""
    return match(box, ((state[0], 1, 1), (state[2], 1, 1), (state[5], 1, 1)))[0]


def certify(spec):
    pending = [(spec['box'], INITIAL, (0,) * 7, 0)]
    checked = 0
    for step in range(spec['steps']):
        following = []
        for box, state, clock, visits in pending:
            checked += 1
            if on_boundary(box, state) is not None and not (step == 0 and spec['starts_on_boundary']):
                raise AssertionError('premature broad boundary visit')
            for observed, added in observations(box, state):
                for part, endpoint in transition(observed, state):
                    following.append((part, endpoint, clock_add(clock, state[0]), visits + added))
        if not following:
            raise AssertionError('empty symbolic coverage')
        pending = following
    for box, state, clock, visits in pending:
        if not all(equal(x, y, box) for x, y in zip(state, spec['target'])):
            raise AssertionError('false boundary-controller endpoint')
        if normalize_clock(clock, box) != normalize_clock(spec['clock'], box):
            raise AssertionError('false boundary-controller clock')
        if visits != spec['visits']:
            raise AssertionError('false boundary-controller terminal count')
    return dict(kind=spec['kind'], final_boxes=len(pending), symbolic_pre_states=checked,
                head_one_returns=spec['steps'], terminal_visits=spec['visits'])


def verify_certificate():
    return [certify(spec) for spec in specifications()]


if __name__ == '__main__':
    import json
    print(json.dumps(verify_certificate(), indent=2))

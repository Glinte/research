"""A finite particle certificate for an unbounded erodible 21-cycle family.

The verifier checks a closed spatial loop, not a finite sample of widths.
Literal sweeps and erasure remain independent checks in the tests/audit.
"""

import json
from pathlib import Path

from controlled_peak import occupancies, velocity


PERIOD = 21
HEAD = (4, 0, 0, 2, 0, 0, 2, 1, 2, 2, 1, 0, 0, 0)
BLOCK = (1, 2, 0, 2, 0, 2, 0, 4, 0, 0, 1, 1, 0, 2, 1, 2, 2, 1, 0, 0, 0)


def certificate():
    path = Path(__file__).with_name('results') / 'period21-particle-pump.json'
    data = json.loads(path.read_text())
    return {name: tuple((tuple(h), tuple(q)) for h, q in data[name])
            for name in ('head', 'block')}


def check_edge(source, target):
    """Check exact next-join requirements using the local particle rule."""
    h, req = source
    k, following = target
    p = len(h)
    for t in range(p):
        gap = 1 + h[t] - k[t]
        if gap < 0 or req[t] not in (-1, int(gap == 0)):
            raise ValueError('incompatible particle gap')
        incoming = h[t] - h[(t + 1) % p]
        outgoing = k[t] - k[(t + 1) % p]
        allowed = []
        for joined in (False, True):
            try:
                actual = velocity(gap, incoming, joined)
            except ValueError:
                continue
            if actual == outgoing:
                allowed.append(int(joined))
        exact = -1 if allowed == [0, 1] else allowed[0] if allowed else None
        if exact != following[t]:
            raise ValueError('incorrect outgoing join requirement')


def verify_certificate(data=None):
    """Certify every repetition from finitely many local equations."""
    data = certificate() if data is None else data
    head, block = data['head'], data['block']
    if len(head) != 14 or len(block) != 21:
        raise ValueError('incorrect spatial lengths')
    if head[0] != ((1,) * PERIOD, (-1,) * PERIOD):
        raise ValueError('incorrect left boundary')
    for h, req in head + block:
        if (len(h) != PERIOD or len(req) != PERIOD or min(h) != 1
                or any(type(x) is not int for x in h + req)
                or any(q not in (-1, 0, 1) for q in req)
                or any(abs(h[t] - h[(t + 1) % PERIOD]) > 1
                       for t in range(PERIOD))):
            raise ValueError('invalid contact-normalized temporal profile')
    if head[-1] != block[-1] or 1 in head[-1][1]:
        raise ValueError('loop must close at an ordinary accepting boundary')
    for source, target in zip(head + block, (head + block)[1:]):
        check_edge(source, target)
    # These phases remain distinct after any number of added particles.
    if len({tuple(h[t] for h, _ in head) for t in range(PERIOD)}) != PERIOD:
        raise ValueError('head does not certify primitive period 21')
    head_positions = tuple(i + 1 - h[0] for i, (h, _) in enumerate(head))
    block_positions = tuple(i + 1 - h[0] for i, (h, _) in enumerate(block))
    if occupancies(head_positions) != HEAD or occupancies(block_positions) != BLOCK:
        raise ValueError('time-zero words disagree')
    return dict(period=PERIOD, head_width=len(head), block_width=len(block),
                local_phase_checks=(len(head) + len(block) - 1) * PERIOD,
                distinct_head_phases=PERIOD)


def family(repetitions):
    if type(repetitions) is not int or repetitions < 0:
        raise ValueError('nonnegative integer repetition count required')
    return HEAD + BLOCK * repetitions


def history(repetitions):
    family(repetitions)  # Validate before allocating the profile word.
    data = certificate()
    profiles = data['head'] + data['block'] * repetitions
    return tuple(occupancies(tuple(i + 1 - h[t]
                                   for i, (h, _) in enumerate(profiles)))
                 for t in range(PERIOD))


def verify_erasure_reduction():
    """Check the finite next-contact maps that prove a uniform block erasure."""
    verify_certificate()
    data = certificate()
    records = {}
    for name in ('head', 'block'):
        delays, endpoints = [], []
        for phase in range(PERIOD):
            elapsed = 0
            for h, _ in reversed(data[name]):
                elapsed += next(wait for wait in range(1, PERIOD + 1)
                                if h[(phase + elapsed + wait) % PERIOD] == 1)
            delays.append(elapsed)
            endpoints.append((phase + elapsed) % PERIOD)
        records[name] = dict(delays=delays, endpoint_phases=endpoints)
    assert records['block']['delays'] == [54 - t + 21 * (t >= 8) for t in range(21)]
    assert records['block']['endpoint_phases'] == [12] * 21
    assert records['head']['delays'] == [37 - t + 21 * (t >= 8) for t in range(21)]
    return records


def erasure_clock(repetitions, phase=0):
    """Exact time to empty A^phase(HEAD BLOCK^k), without expanding the word."""
    if type(repetitions) is not int or repetitions < 0:
        raise ValueError('nonnegative integer repetition count required')
    if type(phase) is not int:
        raise ValueError('integer phase required')
    phase %= PERIOD
    return 63 * repetitions + 37 - phase + 21 * (phase >= 8)

"""Native ordinary dynamics inside blocks with no proper surplus-one cut.

This is a constant-overhead reduction, not a fast period solver. The
literal routines in audit() pay for every reference and embedded sweep.
"""

from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path

from color_one_barrier import barrier_cut
from completion_from_code import catalan
from erasure_profile_audit import Reference
from local_score_obstruction import sector
from snaperz import states, sweep
from surplus_profiles import surplus_cut


BUFFERS = {16: (5,5,0,0,0,0,0,0), 18: (3,3,3,1,0,0,0,0)}


def embed_native(source, buffer_period=16):
    source = catalan(source)
    phase = sector(source)
    if phase is None:
        raise ValueError('an even-sector Catalan state is required')
    if buffer_period not in BUFFERS:
        raise ValueError('buffer period must be 16 or 18')
    q = BUFFERS[buffer_period]
    if phase:
        q = sweep(q)
    return q + source + (0, 0)


def recover_native_count(width, period16, period18, inner_parity18):
    """Decode promised primitive periods and the specified inner parity."""
    if type(width) is not int or width < 2 or width % 2:
        raise ValueError('positive even width is required')
    if any(type(p) is not int or p <= 0 for p in (period16, period18)):
        raise ValueError('positive integer periods are required')
    if type(inner_parity18) is not int or inner_parity18 not in (0, 1):
        raise ValueError('a parity bit is required')
    period = gcd(period16, period18)
    if period % 2 or lcm(period, 16) != period16 or lcm(period, 18) != period18:
        raise ValueError('periods are inconsistent with the buffer factors')
    return dict(period=period, epsilon=inner_parity18,
                pulses=(1 + inner_parity18) * period - width + 1)


def audit():
    scalar = Reference()
    certificates = {}
    for period, root in BUFFERS.items():
        current, orbit = list(root), []
        for t in range(period):
            q = tuple(current)
            assert q not in orbit and q[-1] == 0 and sum(q) == len(q) + 2
            full = q + (0, 0)
            assert barrier_cut(full) == 10 and surplus_cut(full) is None
            assert sector(full) == t % 2
            heights, height = [], 0
            for a in q:
                height += a - 1
                heights.append(height)
            assert min(heights[1:]) >= 2
            orbit.append(q)
            scalar.advance(current)
            assert tuple(current) == sweep(q)
        assert tuple(current) == root
        certificates[period] = orbit
    checked = 0
    for n in range(2, 11, 2):
        for source in states(n):
            phase = sector(source)
            if phase is None:
                continue
            after = list(source)
            scalar.advance(after)
            for period, orbit in certificates.items():
                embedded = embed_native(source, period)
                assert barrier_cut(embedded) == len(embedded)
                assert surplus_cut(embedded) is None
                assert sector(embedded) == phase
                current = list(embedded)
                scalar.advance(current)
                assert tuple(current) == orbit[phase + 1] + tuple(after) + (0, 0)
                checked += 1
    controls = []
    for n in range(2, 25, 2):
        source = (n,) + (0,) * (n - 1)
        period, visits = scalar.cycle(source)
        periods, parity = [], None
        for h in BUFFERS:
            embedded = embed_native(source, h)
            current, count = list(embedded), 0
            expected = lcm(h, period)
            for t in range(1, expected + 1):
                scalar.advance(current)
                count += current[8 + n - 1]
                assert (tuple(current) == embedded) == (t == expected)
            periods.append(expected)
            if h == 18:
                parity = count % 2
        result = recover_native_count(n, *periods, parity)
        assert result == dict(period=period, epsilon=visits % 2,
                              pulses=(1 + visits % 2) * period - n + 1)
        controls.append(dict(width=n, embedded_periods=periods, result=result))
    here = Path(__file__).resolve().parent
    files = ('surplus_core_embedding.py', 'surplus_profiles.py', 'color_one_barrier.py',
             'local_score_obstruction.py', 'completion_from_code.py',
             'erasure_profile_audit.py', 'scalar_counter.py', 'snaperz.py')
    return dict(result='native canonical problems embed in surplus-indecomposable color-one blocks',
                buffer_cycles=certificates, complete_native_transition_checks=checked,
                canonical_controls=controls, reference_work=dict(scalar.work),
                source_sha256={f: sha256((here / f).read_bytes()).hexdigest() for f in files},
                limitations=['This is a reduction, not a runtime lower bound.',
                             'The embedded sources are foreign to their larger canonical cycles.',
                             'The parity readout is an inner coordinate, not the outer terminal.',
                             'Fast powering alone is not claimed to find primitive periods.'])


if __name__ == '__main__':
    (Path(__file__).resolve().parent / 'results/surplus-core-embedding.json').write_text(
        json.dumps(audit(), indent=2) + '\n')

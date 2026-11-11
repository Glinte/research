"""Independent checks of the low-initial-height critical ring reduction.

All cycle counting here is literal verification, not a fast ring oracle.
The two constructed inputs and arithmetic decoder do not discover periods.
"""

from collections import Counter
from hashlib import sha256
from math import lcm
from pathlib import Path
import json

from arithmetic_return_family import inverse_sweep
from critical_canonical_embedding import (HEIGHT_TWO_BUFFERS, canonical_source, embed,
                                          inner_state, recover_ring_count)
from ring_dynamics import preimage_count, ring_inverse
from ring_parking import parking
from snaperz import states, sweep
from stopped_embedding import certify_buffers


def reference_ring(x, work):
    work['reference_ring_sweeps'] += 1
    work['reference_inverse_gates'] += 3*len(x) - 1
    return inverse_sweep(x * 3)[len(x):2*len(x)]


def main():
    work, digest = Counter(), sha256()
    buffers = certify_buffers()
    work['buffer_certificate_sweeps'] = sum(r['sweeps'] for r in buffers.values())
    work['buffer_certificate_gates'] = sum(r['gates'] for r in buffers.values())
    assert HEIGHT_TWO_BUFFERS[4] == buffers[4]['states'][0]
    assert HEIGHT_TWO_BUFFERS[11] == buffers[11]['states'][1]

    for n in range(1, 10):
        for x in states(n):
            for period, buffer in HEIGHT_TWO_BUFFERS.items():
                for phase in range(period):
                    y = embed(x, period, phase)
                    z = embed(inverse_sweep(x), period, phase-1)
                    phase_steps = phase + (phase-1) % period
                    work['validation_buffer_phase_sweeps'] += phase_steps
                    work['validation_buffer_phase_gates'] += phase_steps*(len(buffer)-1)
                    work['validation_inner_sweeps'] += 1
                    work['validation_inner_gates'] += n-1
                    assert ring_inverse(y) == reference_ring(y, work) == z
                    h = parking(y)['odometer']
                    assert (h[0], h[len(buffer)-1], h[len(buffer)]) == (0, 2, 1)
                    assert preimage_count(y) == 1
                    assert y[-1] == x[-1]
                    work['whole_domain_identities'] += 1

    rows = []
    for n in range(1, 26):
        root = x = (n,) + (0,)*(n-1)
        period = visits = 0
        while True:
            visits += x[-1]
            x = sweep(x)
            period += 1
            work['canonical_reference_sweeps'] += 1
            work['canonical_reference_gates'] += n-1
            if x == root:
                break
        measured = {}
        for bperiod, buffer in HEIGHT_TWO_BUFFERS.items():
            start = y = canonical_source(n, bperiod)
            assert max(parking(y)['odometer']) == 2 and max(y) <= 3
            count = 0
            for elapsed in range(1, 1_000_001):
                assert y[0] == y[len(buffer)] == 0 and y[-1] in (0, 1)
                count += y[-1] == 1
                z = reference_ring(y, work)
                assert ring_inverse(y) == z
                y = z
                work['complete_ring_lap_sweeps'] += 1
                if y == start:
                    break
            else:
                raise RuntimeError('explicit ring verification cap exhausted')
            assert elapsed == lcm(period, bperiod)
            assert count == (elapsed//period)*visits
            measured[bperiod] = dict(period=elapsed, last_one_visits=count)
        decoded = recover_ring_count(n, measured[4]['period'], measured[11]['period'],
                                     measured[11]['last_one_visits'] % 2)
        epsilon = visits % 2 if n >= 2 else 0
        assert decoded == dict(period=period, epsilon=epsilon,
                               pulses=(1+epsilon)*period-n+1)
        rows.append(dict(width=n, canonical_visits=visits, rings=measured, **decoded))
        digest.update(repr(rows[-1]).encode())

    large = []
    n = 100003
    for bperiod in HEIGHT_TWO_BUFFERS:
        y = canonical_source(n, bperiod)
        assert max(parking(y)['odometer']) == 2
        for t in range(13):
            assert inner_state(y, bperiod) == (t+1,) + (1,)*(n-t-1) + (0,)*t
            if t < 12:
                y = ring_inverse(y)
                work['large_ramp_sweeps'] += 1
                work['large_ramp_coordinate_updates'] += len(y)
        assert max(parking(y)['odometer']) == 13
        large.append(dict(buffer_period=bperiod, canonical_width=n, ring_width=len(y),
                          elapsed=12, final_height=13,
                          endpoint_sha256=sha256(repr(y).encode()).hexdigest()))

    root_path = Path(__file__).parent
    sources = ('critical_canonical_embedding.py', 'critical_canonical_audit.py',
               'test_critical_canonical_embedding.py', 'stopped_embedding.py',
               'ring_dynamics.py', 'ring_parking.py', 'bulk_stationary.py',
               'arithmetic_return_family.py', 'snaperz.py')
    report = dict(scope='constant-overhead reduction; literal verification is not acceleration',
                  work=dict(work), complete_canonical_widths=rows, large_controls=large,
                  explicit_ring_lap_cap=1_000_000, reference_sha256=digest.hexdigest(),
                  source_sha256={name: sha256((root_path/name).read_bytes()).hexdigest()
                                 for name in sources})
    destination = root_path/'results/critical-canonical-embedding.json'
    destination.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(dict(work=dict(work), complete_ring_laps=2*len(rows),
                          source_hashes=len(sources), result=str(destination))))


if __name__ == '__main__':
    main()

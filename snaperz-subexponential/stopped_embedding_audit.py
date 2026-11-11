"""Bounded, charged audit of the ordinary-to-stopped counting reduction."""

import hashlib
import json
from pathlib import Path

from mass_prefix import partial_sweep
from scalar_counter import streaming_count
from snaperz import states, sweep
from stopped_embedding import (
    certify_buffers, embed, literal_stopped_cycle, recover_count, validate_catalan,
)


def main():
    buffers = certify_buffers()
    whole_domain = dict(max_width=9, states=0, phase_cases=0,
                        source_sweeps=0, full_sweeps=0, stopped_sweeps=0,
                        gate_evaluations=0)
    for n in range(1, whole_domain['max_width'] + 1):
        for x in states(n):
            whole_domain['states'] += 1
            following = sweep(x)
            whole_domain['source_sweeps'] += 1
            whole_domain['gate_evaluations'] += n - 1
            for h, row in buffers.items():
                cycle = row['states']
                for phase, q in enumerate(cycle):
                    y = q + x + (0, 1)
                    validate_catalan(y)
                    expected = cycle[(phase + 1) % h] + following + (0, 1)
                    assert sweep(y) == partial_sweep(y) == expected
                    assert y[-3] == x[-1]
                    whole_domain['phase_cases'] += 1
                    whole_domain['full_sweeps'] += 1
                    whole_domain['stopped_sweeps'] += 1
                    whole_domain['gate_evaluations'] += 2 * (len(y) - 1)

    canonical = []
    for n in (4, 16, 21, 35):
        reference = streaming_count(n)
        assert reference['status'] == 'verified'
        cycles = {}
        for h in buffers:
            start = embed((n,) + (0,) * (n - 1), h)
            cycles[h] = literal_stopped_cycle(start, len(start) - 3)
            assert cycles[h]['status'] == 'returned'
        recovered = recover_count(n, cycles[4]['period'], cycles[11]['period'],
                                  cycles[11]['observed_parity'])
        assert recovered == {key: reference[key] for key in recovered}
        canonical.append(dict(width=n, stopped_cycles=cycles, recovered=recovered,
                              reference=reference,
                              reference_gates=(n - 1) * reference['sweep_evaluations']))

    here = Path(__file__).resolve().parent
    sources = ('stopped_embedding.py', 'test_stopped_embedding.py',
               'stopped_embedding_audit.py', 'stopped-sweep-embedding.md',
               'mass_prefix.py', 'snaperz.py', 'scalar_counter.py')
    result = dict(
        scope='Constant-overhead reduction; all canonical verification cycles are counted literally, with no acceleration claim.',
        buffers=buffers, whole_domain_identity=whole_domain,
        canonical_controls=canonical,
        total_stopped_control_sweeps=sum(c['sweeps'] for r in canonical for c in r['stopped_cycles'].values()),
        total_stopped_control_gates=sum(c['gates'] for r in canonical for c in r['stopped_cycles'].values()),
        total_reference_sweeps=sum(r['reference']['sweep_evaluations'] for r in canonical),
        total_reference_gates=sum(r['reference_gates'] for r in canonical),
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources},
    )
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()

"""Measure binary-height checkpoints on the actual canonical permutation.

These are ordinary canonical gaps, not gaps of the different critical ring.
Both forward implementations are charged on the entire lap.
"""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ring_dynamics import critical_certificate
from scalar_counter import _advance
from snaperz import sweep


def canonical(width):
    root = (width,) + (0,) * (width - 1)
    x, elapsed, visits, hits = root, 0, 0, []
    constructor, independent = Counter(), Counter()
    while True:
        height, binary = 0, True
        for a in x:
            height += a - 1
            constructor['height_coordinates'] += 1
            if height > 1:
                binary = False
                break
        if binary:
            assert critical_certificate(x)['height_span'] <= 1
            independent['full_height_coordinates'] += width
            hits.append(dict(phase=elapsed, state=x,
                             one_prefix_through=visits + x[-1]))
        visits += x[-1]
        y = list(x)
        _advance(y)
        constructor['canonical_sweeps'] += 1
        constructor['canonical_gates'] += width - 1
        endpoint = sweep(x)
        independent['forward_sweeps'] += 1
        independent['forward_gates'] += width - 1
        assert tuple(y) == endpoint
        x, elapsed = endpoint, elapsed + 1
        if x == root:
            break
    edges = []
    for i, source in enumerate(hits):
        target = hits[(i + 1) % len(hits)]
        wrap = int(i == len(hits) - 1)
        gap = target['phase'] - source['phase'] + wrap * elapsed
        observed = (target['one_prefix_through'] - source['one_prefix_through']
                    + wrap * visits)
        edges.append(dict(source_phase=source['phase'], source=source['state'],
                          endpoint=target['state'], clock=gap,
                          terminal_one_visits=observed, parity=observed % 2))
    assert sum(row['clock'] for row in edges) == elapsed
    assert sum(row['terminal_one_visits'] for row in edges) == visits
    return dict(width=width, period=elapsed, terminal_visits=visits,
                checkpoint_count=len(hits), edges=edges,
                maximum_gap=max(row['clock'] for row in edges),
                constructor_work=dict(constructor), independent_work=dict(independent),
                scope='complete ordinary canonical laps; clocks obtained by literal sweeps')


if __name__ == '__main__':
    rows = [canonical(n) for n in (16, 21, 35, 50)]
    paths = ('ring_canonical_section_audit.py', 'ring_dynamics.py',
             'scalar_counter.py', 'snaperz.py')
    result = dict(canonical=rows,
                  source_sha256={p: sha256(Path(p).read_bytes()).hexdigest() for p in paths})
    path = Path('results/ring-canonical-section.json')
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps([{k: row[k] for k in ('width', 'period', 'terminal_visits',
                                           'checkpoint_count', 'maximum_gap')}
                      for row in rows], sort_keys=True))

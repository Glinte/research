"""Audit the orbit-free constructor for weak window filters at several times."""

import argparse
import hashlib
import json
from pathlib import Path

from canonical_membership import suspension_size
from pair_marginal_obstruction import canonical_cycle
from temporal_window_filters import temporal_closure
from window_support_audit import serializable


def audit():
    small, reference_sweeps = [], 0
    for n in range(1, 11):
        constructed = [temporal_closure(n, w, h, edge_cap=1000000)
                       for w in range(1, min(n, 3)+1) for h in (1, 2)]
        orbit = canonical_cycle(n)
        reference_sweeps += len(orbit)
        for result in constructed:
            assert result['status'] == 'complete'
            assert result['states'] >= len(orbit)
            exact = result['states'] == len(orbit)
            if exact:
                assert result['terminal_states'] == sum(x[-1] for x in orbit)
            small.append({**serializable(result), 'reference_period': len(orbit),
                          'canonical_exact_at_this_width': exact})
    comparisons = []
    for n, w, horizons in ((8, 2, (0, 1, 2, 4)), (12, 4, (0, 1, 2, 4)),
                            (16, 2, (0, 1, 2))):
        for h in horizons:
            comparisons.append(serializable(temporal_closure(n, w, h, edge_cap=1000000)))
    bounded = []
    for n, w, h in ((16, 3, 2), (17, 6, 1), (20, 6, 1)):
        bound = suspension_size(n, 16) if n > 16 else None
        result = temporal_closure(n, w, h, edge_cap=1000000, stop_above=bound)
        bounded.append({**serializable(result), 'certified_period_upper_bound': bound})
    directory = Path(__file__).resolve().parent
    sources = ('temporal_filter_audit.py', 'temporal_window_filters.py',
               'window_support_closure.py', 'window_support_audit.py', 'snaperz.py',
               'canonical_membership.py', 'pair_marginal_obstruction.py')
    return {'small_controls': small, 'reference_root_sweeps': reference_sweeps,
            'horizon_comparisons': comparisons, 'bounded_checks': bounded,
            'scope': ['constructors receive no reference orbit or period',
                      'completion proves an invariant superset, not root isolation',
                      'a cap gives no representation conclusion'],
            'source_sha256': {name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
                              for name in sources}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(), indent=2)+'\n')

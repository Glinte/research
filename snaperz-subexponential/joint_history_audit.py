"""Audit orbit-free joint-history construction and its representation limits."""

import argparse
import hashlib
import json
from pathlib import Path

from canonical_membership import suspension_size
from joint_history_windows import joint_closure
from pair_marginal_obstruction import canonical_cycle
from temporal_window_filters import temporal_closure
from window_support_audit import serializable


def audit():
    small, references = [], {}
    for n in range(1, 8):
        constructed = [joint_closure(n, w, h, work_cap=3000000)
                       for w in range(1, min(n, 3)+1) for h in (0, 1, 2)]
        # Reference orbits are obtained only after the constructors finish.
        orbit = references[n] = canonical_cycle(n)
        for result in constructed:
            assert result['status'] == 'complete'
            assert result['states'] >= len(orbit)
            exact = result['states'] == len(orbit)
            if exact:
                assert result['terminal_states'] == sum(x[-1] for x in orbit)
            small.append({**serializable(result), 'reference_period': len(orbit),
                          'canonical_exact_at_this_width': exact})
    comparisons = []
    for n, w, h in ((8, 1, 2), (8, 3, 2), (8, 3, 4), (8, 4, 2),
                     (10, 4, 2), (12, 4, 2), (12, 5, 2)):
        joint = joint_closure(n, w, h, work_cap=10000000)
        separate = temporal_closure(n, w, h, edge_cap=1000000)
        if n not in references:
            references[n] = canonical_cycle(n)
        orbit = references[n]
        row = {'width': n, 'window': w, 'horizon': h, 'reference_period': len(orbit),
               'joint': serializable(joint), 'independent_time': serializable(separate)}
        if joint['status'] == 'complete':
            assert joint['states'] >= len(orbit)
            row['joint_canonical_exact'] = joint['states'] == len(orbit)
            if row['joint_canonical_exact']:
                assert joint['terminal_states'] == sum(x[-1] for x in orbit)
            if separate['status'] == 'complete':
                assert joint['states'] <= separate['states']
                row['strictly_smaller_than_independent_time'] = joint['states'] < separate['states']
        comparisons.append(row)
        print('comparison', n, w, h, joint['status'], joint.get('states'),
              separate['status'], separate.get('states'), flush=True)
    bounds = []
    for n, w, h in ((17, 1, 3), (17, 2, 2), (17, 3, 1), (17, 3, 2),
                     (20, 2, 2), (20, 3, 2), (32, 2, 2), (50, 2, 2)):
        upper = suspension_size(n, 16)
        result = joint_closure(n, w, h, work_cap=2000000, stop_above=upper)
        bounds.append({**serializable(result), 'certified_period_upper_bound': upper,
                       'reference_root_sweeps': 0,
                       'representation_rejected': result['status'] == 'domain_threshold'})
    capped = [serializable(joint_closure(n, w, h, work_cap=10000000))
              for n, w, h in ((12, 3, 2), (16, 3, 2), (16, 6, 1))]
    directory = Path(__file__).resolve().parent
    sources = ('joint_history_windows.py', 'joint_history_audit.py', 'snaperz.py',
               'canonical_membership.py', 'pair_marginal_obstruction.py',
               'temporal_window_filters.py', 'window_support_audit.py')
    return {'small_controls': small, 'joint_vs_independent_time': comparisons,
            'certified_upper_bound_checks': bounds, 'larger_bounded_runs': capped,
            'reference_construction': [{'width': n, 'root_sweeps': len(orbit),
                                        'root_gate_evaluations': len(orbit)*(n-1)}
                                       for n, orbit in sorted(references.items())],
            'scope': ['constructors receive only width, patch dimensions, and explicit budgets',
                      'completion alone does not prove canonical exactness',
                      'threshold rejections use the independently proved suspension bound',
                      'capped runs do not refute representation',
                      'the compiler implements ordinary sweeps, not the induced section map'],
            'source_sha256': {name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
                              for name in sources}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(), indent=2)+'\n')

"""Audit symbolic construction separately from literal reference orbits."""

import argparse
import hashlib
import json
from pathlib import Path

from canonical_membership import suspension_size
from pair_marginal_obstruction import canonical_cycle
from window_support_closure import invariant_closure


def serializable(result):
    result = dict(result)
    tables = result.pop('tables', None)
    if tables is not None:
        encoding = json.dumps([sorted(table) for table in tables], separators=(',', ':'))
        result['table_entries'] = sum(map(len, tables))
        result['tables_sha256'] = hashlib.sha256(encoding.encode()).hexdigest()
    return result


def audit():
    rows, reference_work = [], 0
    for n in range(1, 13):
        # Complete every constructor before obtaining any orbit reference.
        constructed = [(w, invariant_closure(n, w, edge_cap=1000000))
                       for w in range(1, min(n, 6)+1)]
        orbit = canonical_cycle(n)
        reference_work += len(orbit)
        for w, result in constructed:
            row = {'width': n, 'window': w, **serializable(result),
                   'reference_period': len(orbit),
                   'reference_terminal_states': sum(x[-1] for x in orbit)}
            if result['status'] == 'complete':
                assert result['states'] >= len(orbit)
                row['window_representable_at_this_width'] = result['states'] == len(orbit)
                if row['window_representable_at_this_width']:
                    assert result['terminal_states'] == row['reference_terminal_states']
            rows.append(row)
    large = []
    for n, w in ((16, 3), (16, 6)):
        result = invariant_closure(n, w, edge_cap=3000000)
        assert result['status'] == 'complete'
        large.append(serializable(result))
    rejections = []
    for n, w in ((17, 6), (20, 6), (32, 3), (50, 3), (32, 6), (50, 6), (64, 3)):
        upper = suspension_size(n, 16)
        result = invariant_closure(n, w, edge_cap=1000000, stop_above=upper)
        rejections.append({'width': n, 'window': w, 'certified_period_upper_bound': upper,
                           **serializable(result), 'literal_root_sweeps': 0,
                           'window_representation_rejected': result['status'] == 'domain_threshold'})
    directory = Path(__file__).resolve().parent
    sources = ('window_support_closure.py', 'window_support_audit.py', 'snaperz.py',
               'canonical_membership.py', 'arithmetic_return_family.py',
               'pair_marginal_obstruction.py')
    return {'small_width_controls': rows, 'reference_root_sweeps': reference_work,
            'larger_completed_domains': large, 'upper_bound_rejection_checks': rejections,
            'scope': ['exact canonical counting requires window representability',
                      'fixed-point completion alone does not prove root isolation',
                      'capped calculations do not reject representability',
                      'no all-width sublinear window bound is proved'],
            'source_sha256': {name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
                              for name in sources}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(), indent=2)+'\n')

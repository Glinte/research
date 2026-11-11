"""Reproducible construction profiles and hierarchical-filter certificates."""

import argparse
import hashlib
import json
from pathlib import Path

from canonical_membership import suspension_size
from hierarchical_filter_obstruction import certificate
from hierarchical_mass_filters import features, interval_tree, tree_closure
from snaperz import states, sweep


def serializable(result):
    result = dict(result)
    if 'tables' in result:
        tables = result.pop('tables')
        result['final_table_entries'] = sum(map(len, tables))
        raw = json.dumps([sorted(table) for table in tables], separators=(',', ':'))
        result['tables_sha256'] = hashlib.sha256(raw.encode()).hexdigest()
    return result


def audit():
    references, reference_sweeps, reference_gates = {}, 0, 0
    for width in range(1, 13):
        root = (width,)+(0,)*(width-1)
        state, orbit = root, []
        while not orbit or state != root:
            orbit.append(state)
            state = sweep(state)
        references[width] = {'period': len(orbit), 'terminal_states': sum(x[-1] == 1 for x in orbit)}
        reference_sweeps += len(orbit)
        reference_gates += len(orbit)*(width-1)
    profiles = []
    cases = [(n, b, 'balanced') for n in range(1, 11) for b in range(4)]
    cases += [(n, b, shape) for n in (8, 10) for b in range(3) for shape in ('left', 'right')]
    cases += [(12, b, 'balanced') for b in (0, 2, 3)]
    enum_states = 0
    for width, boundary, shape in cases:
        result = tree_closure(width, boundary, shape, work_cap=2000000)
        if result['status'] == 'complete' and width <= 7:
            tree = interval_tree(width, shape)
            accepted = []
            for x in states(width):
                enum_states += 1
                if all(row in table for row, table in zip(features(x, tree, boundary), result['tables'])):
                    accepted.append(x)
            assert len(accepted) == result['states']
            assert sum(x[-1] == 1 for x in accepted) == result['terminal_states']
            assert {sweep(x) for x in accepted} == set(accepted)
        row = serializable(result)
        row['independent_reference'] = references[width]
        row['canonical_exact'] = (result['states'] == references[width]['period']
                                  if result['status'] == 'complete' else None)
        if row['canonical_exact']:
            assert result['terminal_states'] == references[width]['terminal_states']
        profiles.append(row)
    bounds = []
    for n, b in ([(17, b) for b in range(6)] + [(20, b) for b in range(5)]
                 + [(24, b) for b in (0, 1, 3)]):
        upper = suspension_size(n, 16)
        result = tree_closure(n, b, work_cap=3000000, stop_above=upper)
        bounds.append({**serializable(result), 'certified_period_upper_bound': upper})
    capped = [serializable(tree_closure(n, 2, work_cap=2000000)) for n in (32, 50)]
    cert = certificate()
    directory = Path(__file__).resolve().parent
    sources = ('hierarchical_mass_filters.py', 'hierarchical_filter_obstruction.py',
               'hierarchical_filter_audit.py', 'physical_power_rank.py',
               'temporal_triple_obstruction.py', 'pair_marginal_obstruction.py',
               'canonical_membership.py', 'snaperz.py')
    return {'construction_profiles': profiles, 'orbit_free_bound_checks': bounds,
            'larger_capped_profiles': capped, 'obstruction_certificate': cert,
            'independent_reference_sweeps': reference_sweeps,
            'independent_reference_gates': reference_gates,
            'independent_catalan_states_examined': enum_states,
            'constructor_inputs': 'width, tree shape, boundary span, budgets, and optional certified upper bound',
            'complexity': 'exp(O((b+1) log(n+1))) bit operations, including root-seeded invariant closure; polynomial for fixed b',
            'scope': ['completed domains are supersets unless canonical representability is established',
                      'an exceeded work cap is inconclusive',
                      'reference orbits are used only for independent labels after construction',
                      'static adjacent-mass filters have an all-placement false positive at every width 16q',
                      'short-boundary invariant tree domains force exponentially many nonerodible states'],
            'source_sha256': {name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
                              for name in sources}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(), indent=2)+'\n')

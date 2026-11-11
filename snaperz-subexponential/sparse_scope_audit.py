"""Audit sparse-scope constructors and minimum-arity hard-negative tests."""

import argparse
import hashlib
import json
from pathlib import Path

from canonical_membership import suspension_size
from snaperz import sweep
from sparse_rejection import matching_masks, minimum_rejection
from sparse_scope_filters import scope_closure, scope_features, standard_layout


def serializable(result):
    result = dict(result)
    if 'tables' in result:
        tables = result.pop('tables')
        result['table_entries'] = sum(map(len, tables))
        raw = json.dumps([sorted(table) for table in tables], separators=(',', ':'))
        result['tables_sha256'] = hashlib.sha256(raw.encode()).hexdigest()
    return result


def reference_orbit(n, cap=1500000):
    state = root = bytes((n,)+(0,)*(n-1))
    orbit, digest = [], hashlib.sha256()
    while not orbit or state != root:
        if len(orbit) >= cap:
            raise RuntimeError('reference lap cap; no completed diagnostic')
        orbit.append(state)
        digest.update(state)
        state = bytes(sweep(state))
    return orbit, digest.hexdigest()


def audit():
    directory = Path(__file__).resolve().parent
    profiles, bounds, reference_sweeps, reference_gates = [], [], 0, 0
    for n in range(1, 13):
        orbit, _ = reference_orbit(n)
        reference_sweeps += len(orbit)
        reference_gates += len(orbit)*(n-1)
        for shape in ('path', 'fan', 'mirror', 'balanced'):
            for with_mass in (False, True):
                result = scope_closure(standard_layout(n, shape, with_mass), work_cap=1000000)
                row = {**serializable(result), 'shape': shape, 'work_cap': 1000000,
                       'reference_period': len(orbit),
                       'canonical_exact': result['states'] == len(orbit)
                           if result['status'] == 'complete' else None}
                if row['canonical_exact']:
                    assert result['terminal_states'] == sum(x[-1] for x in orbit)
                profiles.append(row)
        print(json.dumps({'stage': 'constructors', 'width': n,
                          'complete': sum(x['status'] == 'complete' for x in profiles[-8:]),
                          'exact': sum(x['canonical_exact'] or False for x in profiles[-8:])}), flush=True)
    cases = [(n, shape, mass, 2000000) for n in (17,20)
             for shape in ('fan', 'mirror', 'balanced') for mass in (False, True)]
    cases += [(n, shape, True, 1000000) for n in (32,50) for shape in ('fan', 'mirror')]
    for n, shape, with_mass, cap in cases:
        upper = suspension_size(n,16)
        result = scope_closure(standard_layout(n,shape,with_mass), work_cap=cap, stop_above=upper)
        row = {**serializable(result), 'shape': shape, 'work_cap': cap,
               'certified_period_upper_bound': upper}
        bounds.append(row)
        print(json.dumps({'stage': 'bound_check', 'width': n, 'shape': shape,
                          'prefix_mass': with_mass, 'status': result['status'],
                          'states': result.get('states')}), flush=True)
    saved = json.loads((directory/'results/window-hull-spans.json').read_text())
    rejections, rejection_sweeps, rejection_gates = [], 0, 0
    for n in (13,19,27,32,34,40,50,69):
        previous = next(row for row in saved['profiles'] if row['width'] == n)
        negative = previous['witness']
        orbit, digest = reference_orbit(n)
        assert len(orbit) == previous['positive_states'] and bytes(negative) not in orbit
        rejection_sweeps += len(orbit)
        rejection_gates += len(orbit)*(n-1)
        for with_mass in (False,True):
            encoded = matching_masks(orbit, negative, with_mass)
            result = minimum_rejection(encoded, max_arity=5, scope_cap=1000000)
            row = {'width': n, 'minimum_static_span': previous['minimum_span'],
                   'negative': negative, 'orbit_sha256': digest,
                   'erodible_suspension_certified': previous.get('minimum_certified_on_erodible_suspension',False),
                   **{k:v for k,v in encoded.items() if k != 'masks'}, **result}
            if result['status'] == 'rejected':
                scope = result['scope']
                row['target_labels'] = scope_features(negative, (scope,), with_mass)[0]
                assert all(scope_features(x, (scope,), with_mass)[0] != row['target_labels'] for x in orbit)
            rejections.append(row)
            print(json.dumps({'stage':'sparse_rejection','width':n,'prefix_mass':with_mass,
                              'status':result['status'],'minimum_arity':result.get('minimum_arity'),
                              'scope':result.get('scope')}),flush=True)
    sources = ('sparse_scope_filters.py','sparse_scope_audit.py','sparse_rejection.py',
               'snaperz.py','canonical_membership.py','arithmetic_return_family.py')
    return {'constructor_profiles':profiles,'orbit_free_bound_checks':bounds,
            'sparse_rejections':rejections,'constructor_label_sweeps':reference_sweeps,
            'constructor_label_gates':reference_gates,'rejection_reference_sweeps':rejection_sweeps,
            'rejection_reference_gates':rejection_gates,
            'scope':['root-seeded constructors receive no canonical orbit or feature tables',
                     'completed domains need not be canonical; caps are inconclusive',
                     'minimum-arity diagnostics read complete positive laps',
                     'a rejected individual witness does not establish an exact membership representation',
                     'input decompositions and feature layouts are explicit; their discovery is not solved'],
            'source_sha256':{name:hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in sources},
            'input_sha256':{'results/window-hull-spans.json':hashlib.sha256(
                (directory/'results/window-hull-spans.json').read_bytes()).hexdigest()}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(),indent=2)+'\n')

"""Audit additive-cone temporal filters, window compilation, and blind spots."""

import argparse
import hashlib
import json
from pathlib import Path

from canonical_membership import suspension_size
from hierarchical_mass_filters import tree_closure
from joint_history_windows import history_patches, joint_closure
from snaperz import states, sweep
from temporal_tree_filters import temporal_closure
from temporal_tree_obstruction import certificates
from window_cone_compilation import compile_cones, count_compiled
from window_support_closure import invariant_closure


def serializable(result):
    result = dict(result)
    if 'tables' in result:
        tables = result.pop('tables')
        result['final_table_entries'] = sum(map(len, tables))
        raw = json.dumps([sorted(t) for t in tables], separators=(',', ':'))
        result['tables_sha256'] = hashlib.sha256(raw.encode()).hexdigest()
    return result


def audit():
    orbits, reference_sweeps, reference_gates = {}, 0, 0
    for n in range(1, 13):
        root, orbit = (n,)+(0,)*(n-1), []
        x = root
        while not orbit or x != root:
            orbit.append(x)
            x = sweep(x)
        orbits[n] = orbit
        reference_sweeps += len(orbit)
        reference_gates += len(orbit)*(n-1)
    cases = [(n, b, 1) for n in range(1, 8) for b in (0, 1)]
    cases += [(n, 0, 2) for n in range(1, 7)]
    cases += [(8, b, h) for b, h in ((0, 1), (1, 1), (2, 1), (0, 2))]
    cases += [(10, 1, 1), (12, 1, 1)]
    profiles, static = [], {}
    for n, b, h in cases:
        cap = 10000000 if (n, b, h) == (8, 2, 1) else 3000000
        result = temporal_closure(n, b, h, work_cap=cap)
        if (n, b) not in static:
            static[(n, b)] = serializable(tree_closure(n, b, work_cap=2000000))
        row = serializable(result)
        row['work_cap'] = cap
        row['canonical_period_reference'] = len(orbits[n])
        row['canonical_exact'] = result['states'] == len(orbits[n]) if result['status'] == 'complete' else None
        if row['canonical_exact']:
            assert result['terminal_states'] == sum(x[-1] == 1 for x in orbits[n])
        row['static_comparison'] = {'status': static[(n, b)]['status'],
                                    'states': static[(n, b)].get('states')}
        profiles.append(row)
    bounds = []
    for n, b, h in ((17, 0, 1), (17, 1, 1), (17, 2, 1), (20, 0, 1), (20, 1, 1)):
        upper = suspension_size(n, 16)
        result = temporal_closure(n, b, h, work_cap=3000000, stop_above=upper)
        bounds.append({**serializable(result), 'certified_period_upper_bound': upper})
    translations = []
    for n in range(1, 7):
        for w, h in ((1, 1), (min(2, n), 1), (min(2, n), 2)):
            tables = [set(words) for words in zip(*(history_patches(x, w, h) for x in orbits[n]))]
            accepted = [x for x in states(n) if all(word in table for word, table in
                        zip(history_patches(x, w, h), tables))]
            result = compile_cones(n, w, h, tables)
            counts = count_compiled(result)
            assert (counts['states'], counts['terminal_states']) == (
                len(accepted), sum(x[-1] == 1 for x in accepted))
            translations.append({k: v for k, v in result.items() if k not in ('tables', 'terminal_tables')}
                                | counts | {'input_table_entries': sum(map(len, tables)),
                                            'output_table_entries': sum(map(len, result['tables']))})
    dominance = []
    for n, w, h in ((6, 1, 1), (6, 2, 1), (7, 2, 1), (8, 1, 2), (8, 3, 2),
                    (10, 3, 1), (12, 4, 2)):
        joint = joint_closure(n, w, h, work_cap=5000000)
        span = min(n, w+2*h)
        static_window = invariant_closure(n, span, edge_cap=5000000)
        if joint['status'] == static_window['status'] == 'complete':
            assert static_window['states'] <= joint['states']
        dominance.append({'width': n, 'window': w, 'horizon': h, 'cone_span': span,
                          'joint': serializable(joint), 'static_cone': serializable(static_window)})
    directory = Path(__file__).resolve().parent
    sources = ('temporal_tree_filters.py', 'temporal_tree_obstruction.py', 'window_cone_compilation.py',
               'mass_window_words.py',
               'temporal_tree_audit.py', 'hierarchical_mass_filters.py', 'joint_history_windows.py',
               'window_support_closure.py', 'arithmetic_return_family.py', 'canonical_membership.py',
               'temporal_triple_obstruction.py', 'pair_marginal_obstruction.py', 'snaperz.py')
    return {'temporal_tree_profiles': profiles, 'static_tree_profiles': list(static.values()),
            'orbit_free_bound_checks': bounds, 'window_translations': translations,
            'static_cone_dominance': dominance, 'temporal_obstructions': certificates(),
            'reference_sweeps': reference_sweeps, 'reference_gate_evaluations': reference_gates,
            'scope': ['root-seeded constructors receive no reference orbit',
                      'window translations take explicitly supplied tables; their reference-label cost is separate',
                      'complete domains need not be canonical; work caps are inconclusive',
                      'the additive b+h and w+2h bounds include table construction or input reading as stated',
                      'temporal quiet witnesses are nonerodible and use the specified aligned tree'],
            'source_sha256': {name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
                              for name in sources}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(), indent=2)+'\n')

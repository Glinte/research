"""Audit eternal-survivor certificates and exact finite escape horizons."""

import argparse
import hashlib
import json
from pathlib import Path

from canonical_membership import normalize_to_section
from eroding_prefix import ErasureClassifier, ErasureLimit
from pair_marginal_obstruction import canonical_cycle, initial_history
from snaperz import sweep
from temporal_triple_obstruction import (
    HORIZON, PERIOD, certificate, erodible_pair_certificate, phase_word,
)
from temporal_window_filters import temporal_projection
from window_survival import DomainLimit, enumerate_window_domain, survival_kernel


def classify(eraser, state):
    try:
        core, depth = eraser.classify(state)
        return {'status': 'complete', 'eventual_width': core, 'erasure_time': depth}
    except ErasureLimit:
        return {'status': 'incomplete', 'reason': 'erasure_state_cap'}


def audit():
    proof = certificate()
    quiet_cycle, lifts = proof['quiet_cycle'], []
    for blocks in (1, 2, 3, 8, 17, 65):
        n = 16*blocks
        canonical = initial_history(n, HORIZON)
        base = initial_history(16, HORIZON)
        assert all(x == b*blocks for x, b in zip(canonical, base))
        tables = [{x[i:i+3] for x in canonical} for i in range(n-2)]
        phases = tuple((7*i*i+3*i) % PERIOD for i in range(blocks))
        x = phase_word(phases, quiet_cycle)
        for _ in range(PERIOD):
            assert all(x[i:i+3] in table for i, table in enumerate(tables))
            assert x[-1] == 0
            phases = tuple((t+1) % PERIOD for t in phases)
            x = sweep(x)
            assert x == phase_word(phases, quiet_cycle)
        lifts.append({'width': n, 'certified_family_size': PERIOD**blocks,
                      'certified_distinct_cycles': PERIOD**(blocks-1),
                      'literal_canonical_sweeps': HORIZON, 'literal_quiet_sweeps': PERIOD,
                      'replayed_base_sweeps': HORIZON,
                      'literal_gate_evaluations': (HORIZON+PERIOD)*(n-1)+HORIZON*15,
                      'triple_tests': PERIOD*(n-2)})

    cases = [(n, 2) for n in range(4, 17)] + [
        (16, 3), (16, 4), (17, 3), (17, 4), (18, 3), (18, 4),
        (20, 3), (20, 4), (20, 6), (24, 4), (24, 6), (32, 4), (32, 6)]
    orbits, rows = {}, []
    eraser = ErasureClassifier(max_states=500000)
    for n, w in cases:
        if n not in orbits:
            orbits[n] = canonical_cycle(n)
        orbit = orbits[n]
        tables = [{x[i:i+w] for x in orbit} for i in range(n-w+1)]
        projection = temporal_projection(n, w, 0, tables, edge_cap=3000000)
        row = {'width': n, 'window': w, 'reference_period': len(orbit),
               'table_construction_tuple_tests': len(orbit)*(n-w+1),
               'domain_size': projection['states'], 'projection_dag_edges': projection['dag_edges'],
               'domain_state_threshold': 300000, 'enumeration_node_cap': 5000000}
        if projection['states'] > row['domain_state_threshold']:
            row.update(status='not_enumerated', reason='domain_state_threshold')
            rows.append(row)
            continue
        try:
            enumerated = enumerate_window_domain(n, w, tables, row['enumeration_node_cap'])
        except DomainLimit as error:
            row.update(status='incomplete', reason='enumeration_node_cap',
                       attempted_nodes=error.nodes, accepted_states_seen=error.states)
            rows.append(row)
            continue
        domain = enumerated['states']
        assert len(domain) == projection['states']
        result = survival_kernel(domain)
        cycles = result.pop('cycles')
        canonical_cycles = [cycle for cycle in cycles if orbit[0] in cycle]
        assert len(canonical_cycles) == 1 and set(canonical_cycles[0]) == set(orbit)
        foreign = [cycle for cycle in cycles if orbit[0] not in cycle]
        row.update(status='complete', **result, search_nodes=enumerated['search_nodes'],
                   literal_domain_sweep_gates=len(domain)*(n-1),
                   eternal_domain_size=sum(map(len, cycles)),
                   foreign_cycle_states=sum(map(len, foreign)), foreign_cycles=[])
        for cycle in foreign:
            item = {'start': cycle[0], 'period': len(cycle), 'erasure': classify(eraser, cycle[0])}
            if n > 16:
                item['sixteen_section_test'] = normalize_to_section(cycle[0])
            row['foreign_cycles'].append(item)
        row['minimum_exact_horizon'] = None if foreign else result['maximum_escape_time']
        row['finite_horizon_can_isolate_canonical'] = not foreign
        if result['maximum_escape_witness'] is not None:
            row['maximum_escape_witness_erasure'] = classify(eraser, result['maximum_escape_witness'])
            if n > 16:
                row['maximum_escape_witness_sixteen_section'] = normalize_to_section(
                    result['maximum_escape_witness'])
        rows.append(row)
        print(n, w, 'domain', len(domain), 'eternal', row['eternal_domain_size'],
              'horizon', row['minimum_exact_horizon'], flush=True)
    # Joint temporal words retain information lost by separate allowed-value checks.
    orbit = orbits[16]
    for length in (1, 2, 3):
        for i in range(16):
            allowed = {tuple(orbit[(t+s) % len(orbit)][i] for s in range(length))
                       for t in range(len(orbit))}
            assert all(tuple(quiet_cycle[(t+s) % PERIOD][i] for s in range(length)) in allowed
                       for t in range(PERIOD))
    word = tuple(quiet_cycle[(13+s) % PERIOD][10] for s in range(4))
    assert word == (1, 1, 4, 3)
    assert all(tuple(orbit[(t+s) % len(orbit)][10] for s in range(4)) != word
               for t in range(len(orbit)))
    joint_control = {'width': 16, 'zero_based_coordinate': 10, 'quiet_start_phase': 13,
                     'forbidden_canonical_word': word, 'quiet_period': PERIOD,
                     'all_unary_words_of_length_at_most_three_pass': True,
                     'canonical_history_tuples_constructed': len(orbit)*(3*16+1),
                     'quiet_history_tuples_checked': PERIOD*3*16+1,
                     'scope': 'finite width sixteen; joint temporal words are different filters'}
    directory = Path(__file__).resolve().parent
    sources = ('temporal_survival_audit.py', 'temporal_triple_obstruction.py', 'window_survival.py',
               'temporal_window_filters.py', 'window_support_closure.py', 'snaperz.py',
               'eroding_prefix.py', 'canonical_membership.py', 'pair_marginal_obstruction.py')
    return {'eternal_triple_certificate': proof,
            'erodible_pair_cycle_certificate': erodible_pair_certificate(),
            'joint_time_countercontrol': joint_control,
            'independent_lift_checks': lifts,
            'survival_profiles': rows,
            'reference_construction': [{'width': n, 'root_sweeps': len(orbit),
                                        'root_gate_evaluations': len(orbit)*(n-1)}
                                       for n, orbit in sorted(orbits.items())],
            'erasure_work': eraser.statistics(),
            'scope': ['the exponential family is nonerodible and excluded by the sixteen-zero filter',
                      'the theorem covers individually sound single-time consecutive-triple tests',
                      'finite kernel profiles use complete reference orbits and domain enumeration',
                      'not-enumerated and capped profiles give no eternal-survival conclusion'],
            'source_sha256': {name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
                              for name in sources}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(), indent=2)+'\n')

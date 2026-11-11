"""Finite controls and filtered collision for compositional invariants."""

from collections import Counter
import hashlib
import json
from pathlib import Path
import time

from canonical_membership import normalize_to_section
from arithmetic_return_family import work_ledger
from eroding_prefix import ErasureClassifier
from recursive_invariant_obstruction import (context_reduction,
                                             leading_one_return,
                                             root_block_composition,
                                             verify_context_reduction)
from scalar_counter import _advance
from snaperz import states, sweep


def root_lap(width, targets=(), cap=2000000):
    current, terminal, hits = [width]+[0]*(width-1), 0, []
    phases = {tuple(x): None for x in targets}
    for phase in range(cap):
        state = tuple(current)
        if state in phases:
            phases[state] = phase
        parts = root_block_composition(state)
        if parts is not None:
            hits.append({'phase': phase, 'composition': parts})
        terminal += current[-1]
        _advance(current)
        if current[0] == width:
            period = phase+1
            break
    else:
        raise RuntimeError('root replay cap reached; no completed orbit claim')
    gaps = [(hits[(i+1) % len(hits)]['phase']-hit['phase']) % period or period
            for i, hit in enumerate(hits)]
    assert sum(gaps) == period
    return {'width': width, 'period': period, 'terminal_one_count': terminal,
            'root_block_visits': hits, 'return_gaps': gaps,
            'maximum_gap': max(gaps),
            'target_phases': [{'state': x, 'phase': t} for x, t in phases.items()],
            'work': {'literal_sweeps': period, 'literal_gates': period*(width-1),
                     'root_block_tests': period,
                     # Validation, block heads, slices, and their scans
                     # together read at most four word lengths per test.
                     'root_block_coordinate_reads_bound': 4*width*period}}


def audit():
    started, counts, widths = time.monotonic(), Counter(), []
    for n in range(1, 11):
        count, maximum = 0, 0
        for state in states(n):
            certificate = context_reduction(state)
            checked = verify_context_reduction(certificate)
            count += 1
            maximum = max(maximum, checked['gates'])
            counts['certificate_construction_sweeps'] += checked['sweeps']
            counts['certificate_construction_gates'] += checked['gates']
            counts['independent_certificate_replay_sweeps'] += checked['sweeps']
            counts['independent_certificate_replay_gates'] += checked['gates']
        counts['small_domain_states_generated'] += count
        widths.append({'width': n, 'states': count, 'maximum_certificate_gates': maximum,
                       'proved_gate_bound': n*(n-1)*(2*n-1)//6})
    print('Contextual certificates verified on complete small domains.', flush=True)

    joint_rows = []
    for n in range(1, 11):
        root = (n,)+(0,)*(n-1)
        reached, pending, work = {root}, [root], work_ledger()
        while pending:
            state = pending.pop()
            for after in (sweep(state), leading_one_return(state, work)[0]):
                if after not in reached:
                    reached.add(after)
                    pending.append(after)
        domain = set(states(n))
        counts['joint_graph_control_states_generated'] += len(domain)
        assert reached == domain
        joint_rows.append({'width': n, 'reached_states': len(reached),
                           'ordinary_sweeps': len(reached),
                           'ordinary_gates': len(reached)*(n-1),
                           'return_evaluation_work': work})

    classifier = ErasureClassifier()
    closure_rows, left, right = [], {()}, {()}
    for n in range(1, 11):
        domains, row = [], {'width': n}
        for label, seeds in [('left', {(1,)+x for x in left}),
                             ('right', {x+(1,) for x in right})]:
            pending, reached, sweeps = list(seeds), set(seeds), 0
            while pending:
                after = sweep(pending.pop())
                sweeps += 1
                if after not in reached:
                    reached.add(after)
                    pending.append(after)
            domains.append(reached)
            row[label] = {'seeds': len(seeds), 'closure_states': len(reached),
                          'sweeps': sweeps, 'gates': sweeps*(n-1)}
        left, right = domains
        complete = set(states(n))
        counts['closure_control_states_generated'] += len(complete)
        assert left == complete
        assert right == {x for x in complete if classifier.classify(x)[0] == 0}
        assert len(right) >= 2**(n-1)
        closure_rows.append(row)

    domain_parent, domain_child = (1, 1, 2, 1, 0), (1, 2, 1, 0)
    assert classifier.classify(domain_parent) == (0, 8)
    assert classifier.classify(domain_child) == (4, None)
    domain = {'parent': domain_parent, 'parent_core': 0, 'parent_erasure_time': 8,
              'tail': domain_child, 'tail_core': 4}

    missed = current = (1, 1, 2, 0, 1, 1, 3, 0, 2, 0, 0)
    orbit = []
    while not orbit or current != missed:
        assert len(orbit) < 1000
        assert root_block_composition(current) is None
        orbit.append(current)
        current = sweep(current)
    assert len(orbit) == 36 and classifier.classify(missed) == (0, 44)
    missed_record = {'seed': missed, 'period': len(orbit), 'erasure_time': 44,
                     'root_block_visits': 0, 'complete_cycle': orbit,
                     'literal_sweeps': len(orbit), 'literal_gates': 10*len(orbit)}

    # The two suffixes are on exactly the same ordinary canonical orbit.
    tail_root, tail_ones = (18,)+(0,)*17, (1,)*18
    tail = tail_root
    for _ in range(17):
        tail = sweep(tail)
    assert tail == tail_ones
    left = (1,)*32
    positive, negative = left+tail_ones, left+tail_root
    assert root_block_composition(positive) == (1,)*50
    assert root_block_composition(negative) == (1,)*32+(18,)
    normalizations = [normalize_to_section(x) for x in (positive, negative)]
    assert all(x['status'] == 'in_suspension' for x in normalizations)
    assert all(x['normalization_sweeps'] == 451 for x in normalizations)

    root_rows = [root_lap(n) for n in (4, 8, 12, 16, 20, 24, 32, 35)]
    row50 = root_lap(50, [positive, negative])
    assert row50['period'] == 439822 and row50['terminal_one_count'] == 71672
    assert [x['phase'] for x in row50['target_phases']] == [49, None]
    assert len(row50['root_block_visits']) == 10 and row50['maximum_gap'] == 439763
    root_rows.append(row50)
    print('Filtered same-child-orbit collision verified by a complete root lap.', flush=True)

    collision = {'width': 50, 'common_left': left,
                 'positive_tail': tail_ones, 'negative_tail': tail_root,
                 'tail_orbit_equality_certificate': {'sweeps': 17, 'gates': 17*17},
                 'canonical_parent': positive, 'noncanonical_parent': negative,
                 'erodibility_reason': 'both parents are concatenations of roots',
                 'normalizations': normalizations,
                 'parent_membership_check': 'complete width-50 root replay in root_laps'}
    base = Path(__file__).parent
    sources = ['recursive_invariant_obstruction.py', 'recursive_invariant_audit.py',
               'snaperz.py', 'scalar_counter.py', 'canonical_membership.py',
               'eroding_prefix.py', 'sixteen_section.py', 'arithmetic_return_family.py']
    return {'status': 'verified', 'contextual_certificates': widths, 'work': dict(counts),
            'joint_A_EP_transitivity': joint_rows,
            'left_and_right_closures': closure_rows,
            'erodible_domain_qualification': domain,
            'root_block_section_missed_cycle': missed_record,
            'erasure_classification_work': classifier.statistics(),
            'filtered_compositional_collision': collision, 'root_laps': root_rows,
            'source_sha256': {name: hashlib.sha256((base/name).read_bytes()).hexdigest()
                              for name in sources},
            'elapsed_seconds': time.monotonic()-started,
            'limitations': ['Contextual reductions are not full-width physical trajectories.',
                            'The all-width collapse assumes full-domain invariance and coherent prefix composition.',
                            'The filtered compositional collision is independently verified at width 50.',
                            'Phase-sensitive hidden states and differently typed return dynamics remain open.',
                            'Few observed root-block visits do not bound their return-computation cost.']}


if __name__ == '__main__':
    result = audit()
    path = Path(__file__).with_name('results')/'recursive-invariant-obstruction.json'
    path.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'output': str(path), 'work': result['work'],
                      'root_lap_sweeps': sum(row['work']['literal_sweeps'] for row in result['root_laps']),
                      'seconds': result['elapsed_seconds']}, indent=2))

"""Charge cold membership, indexed queries, and the static counting readout."""

from collections import Counter
import hashlib
import json
from pathlib import Path
import time

from canonical_membership import (MembershipIndex, build_membership_index,
                                  canonical_membership, suspension_size)
from scalar_counter import _advance, streaming_count
from snaperz import states
from static_orbit_counts import pulse_count_from_orbit_counts, streaming_static_count


def root_set(width):
    current = [width]+[0]*(width-1)
    orbit = set()
    while True:
        orbit.add(tuple(current))
        _advance(current)
        if current[0] == width:
            return orbit


def audit(progress=None):
    small, work = [], Counter()
    for width in range(1, 12):
        orbit = root_set(width)
        work['small_reference_sweeps'] += len(orbit)
        work['small_reference_gates'] += len(orbit)*(width-1)
        index = build_membership_index(width) if width >= 4 else None
        reasons = Counter()
        accepted = terminal = suspension = 0
        for state in states(width):
            result = canonical_membership(state, max_return_steps=256)
            assert result['status'] != 'undecided'
            assert (result['status'] == 'canonical') == (state in orbit)
            reasons[result['reason']] += 1
            work['cold_query_gates'] += result['total_gates']
            if result['status'] == 'canonical':
                accepted += 1
                terminal += state[-1]
            if index is not None:
                query = index.query(state)
                assert (query['status'] == 'canonical') == (state in orbit)
                work['indexed_query_gates'] += query['query_gates']
                suspension += query['normalization']['status'] == 'in_suspension'
        assert accepted == len(orbit)
        row = {'width': width, 'states': sum(reasons.values()), 'cold_query_reasons': dict(reasons),
               'accepted_states': accepted, 'accepted_terminal_states': terminal,
               'static_count': pulse_count_from_orbit_counts(width, accepted, terminal)}
        if index is not None:
            assert suspension == suspension_size(width, index.removed)
            assert index.period == accepted
            row.update({'removed': index.removed, 'suspension_states': suspension,
                        'indexed_section_states': len(index.members),
                        'index_construction_work': index.construction_work})
        small.append(row)
    if progress:
        progress('all canonical memberships through width eleven verified')

    counts = []
    for width in list(range(1, 37))+[40, 50]:
        literal = streaming_count(width)
        static = streaming_static_count(width)
        assert literal['status'] == static['status'] == 'verified'
        assert all(literal[key] == static[key] for key in ('period', 'epsilon', 'pulses'))
        assert static['sweep_evaluations'] == static['period']
        counts.append({'width': width, 'midpoint_replay_reference': literal,
                       'one_lap_static_count': static})
    if progress:
        progress('38 complete pulse counts agree with independent midpoint replay')

    source = Path(__file__).with_name('results')/'histogram-obstruction.json'
    raw = source.read_bytes()
    pair = json.loads(raw)['actual_long_wait_collision']['selected_collision']
    def root(n):
        return (n,)+(0,)*(n-1)
    inputs = {'root': root(50), 'all_ones': (1,)*50,
              'saved_canonical_target': tuple(pair['original_state']),
              'saved_erodible_lookalike': tuple(pair['alternative_state']),
              'R4_then_ones': root(4)+(1,)*46,
              'R4_R46': root(4)+root(46),
              'R16_R34': root(16)+root(34),
              'R25_R25': root(25)+root(25)}
    # Fresh literal membership labels. Retain only requested phase matches.
    matches = {name: [] for name in inputs}
    lookup = {state: name for name, state in inputs.items()}
    current, period = list(root(50)), 0
    started = time.monotonic()
    while True:
        name = lookup.get(tuple(current))
        if name is not None:
            matches[name].append(period)
        _advance(current)
        period += 1
        if current[0] == 50:
            break
    label_seconds = time.monotonic()-started
    assert period == counts[-1]['one_lap_static_count']['period']
    started = time.monotonic()
    index = build_membership_index(50)
    build_seconds = time.monotonic()-started
    assert isinstance(index, MembershipIndex) and index.period == period
    construction_sweeps = sum(index.construction_work[key] for key in
                              ('full_sweeps', 'tail_sweeps', 'injection_sweeps'))
    assert construction_sweeps == period-1
    queries = []
    for name, state in inputs.items():
        expected = 'canonical' if matches[name] else 'noncanonical'
        started = time.monotonic()
        cold = canonical_membership(state, max_return_steps=1024)
        cold_seconds = time.monotonic()-started
        if cold['status'] != 'undecided':
            assert cold['status'] == expected
        if cold['status'] == 'canonical':
            assert (matches[name][0]+cold['elapsed_to_root']) % period == 0
        started = time.monotonic()
        indexed = index.query(state)
        query_seconds = time.monotonic()-started
        assert indexed['status'] == expected
        queries.append({'name': name, 'input': state, 'literal_root_phases': matches[name],
                        'expected_status': expected, 'cold': cold, 'cold_seconds': cold_seconds,
                        'indexed': indexed, 'indexed_seconds': query_seconds})
        if progress:
            progress(f'{name}: cold={cold["status"]}, indexed={indexed["status"]}')
    return {'small_membership_audit': small, 'small_query_work': dict(work),
            'complete_static_counts': counts, 'source_sha256': hashlib.sha256(raw).hexdigest(),
            'large_index': {'width': 50, 'removed': index.removed, 'period': period,
                            'stored_section_states': len(index.members),
                            'stored_state_coordinates': sum(map(len, index.members)),
                            'full_physical_orbit_coordinates': 50*period,
                            'construction_work': index.construction_work,
                            'construction_sweeps': construction_sweeps,
                            'construction_seconds': build_seconds},
            'large_literal_label_work': {'sweeps': period, 'gates': 49*period,
                                         'seconds': label_seconds, 'queried_states': len(inputs)},
            'large_queries': queries,
            'limitations': ['the suspension is an invariant superset, not the canonical orbit',
                            'cold return-budget exhaustion remains undecided',
                            'the index constructor explicitly traverses its root return cycle',
                            'logical coordinate counts exclude container and integer overhead',
                            'single-run timings are not statistical benchmarks',
                            'fast point membership does not by itself supply fast model counting',
                            'no subexponential constructor has been established']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    result = audit(lambda line: print(line, flush=True))
    Path(args.output).write_text(json.dumps(result, indent=2)+'\n')

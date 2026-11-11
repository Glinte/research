"""Recover section clocks by counting first-event endpoint fibres.

The theorem needs no orbit enumeration. This finite verifier deliberately
enumerates the entire Catalan domain to construct its endpoint relation;
that exponential cost is reported and is not a proposed fast constructor.
"""

from collections import Counter
import json
from pathlib import Path

from scalar_counter import _advance, streaming_count
from snaperz import catalan_number, states


def endpoint_table(width, max_states=1000000):
    if type(width) is not int or width < 1 or catalan_number(width) > max_states:
        raise ValueError('positive width within the explicit domain budget required')
    domain = list(states(width))
    remaining, table = set(domain), {}
    cycles = shielded_cycles = sweeps = 0
    for initial in domain:
        if initial not in remaining:
            continue
        state, orbit = list(initial), []
        while tuple(state) in remaining:
            key = tuple(state)
            remaining.remove(key)
            orbit.append(key)
            _advance(state)
            sweeps += 1
        assert tuple(state) == initial
        cycles += 1
        section = [i for i, x in enumerate(orbit) if x[-1] == 1]
        if not section:
            shielded_cycles += 1
            continue
        # For each section target, assign the preceding positive-time
        # interval, including the previous section state but not the target.
        for i, target in enumerate(section):
            previous = section[i-1] if i else section[-1]-len(orbit)
            for phase in range(previous, target):
                table[orbit[phase % len(orbit)]] = orbit[target]
    assert len(set(table.values())) == catalan_number(width-1)
    return table, {
        'domain_states_constructed': len(domain), 'ordinary_cycles': cycles,
        'shielded_cycles': shielded_cycles, 'physical_sweeps': sweeps,
        'physical_gate_evaluations': sweeps*(width-1),
        'endpoint_rows_retained': len(table),
        'endpoint_coordinates_retained': 2*width*len(table),
        'section_targets': len(set(table.values())),
    }


def count_from_table(width, table):
    """Count from endpoint rows alone; no physical clocks are supplied."""
    fibres = Counter(table.values())
    initial = (1,)*width
    state, elapsed, visits = initial, 0, {}
    while state not in visits:
        assert state[-1] == 1
        visits[state] = elapsed
        target = table[state]
        elapsed += fibres[target]
        state = target
    if state != initial:
        raise ValueError('the supplied endpoint relation is not a section permutation')
    epsilon = 0
    if elapsed % 2 == 0:
        # A^(width-1) R_width is the all-one section state. The midpoint
        # is positive exactly when its relative time is a section visit.
        relative = (elapsed//2-(width-1)) % elapsed
        epsilon = int(relative in set(visits.values()))
    return {'width': width, 'period': elapsed, 'epsilon': epsilon,
            'pulses': (1+epsilon)*elapsed-width+1,
            'canonical_section_visits': len(visits),
            'canonical_max_gap': max(fibres[table[x]] for x in visits),
            'work': {'endpoint_rows_counted': len(table),
                     'fibre_counters_retained': len(fibres),
                     'section_endpoint_lookups': len(visits),
                     'section_clocks_retained': len(visits)}}


def count_runs_from_tables(width, table, lower_table=None):
    """Batch entire one/zero runs using endpoint relations at n and n-1."""
    if width == 1:
        return {'width': 1, 'period': 1, 'epsilon': 0, 'pulses': 1,
                'positive_runs': 1, 'terminal_one_states': 1,
                'maximum_one_run': 1, 'maximum_zero_run': 0,
                'work': {'endpoint_rows_counted': 0, 'endpoint_queries': 0,
                         'fibre_queries': 0, 'run_intervals_retained': 1}}
    if lower_table is None:
        raise ValueError('the width n-1 endpoint relation is required')
    fibres, lower_fibres = Counter(table.values()), Counter(lower_table.values())
    initial = state = (1,)*width
    elapsed, visited, intervals = 0, set(), []
    one_lengths, zero_lengths = [], []
    while state not in visited:
        visited.add(state)
        assert state[-2:] == (1, 1)
        lower_target = lower_table[state[:-1]]
        positive = lower_fibres[lower_target]
        first_zero = lower_target[:-1]+(2, 0)
        target = table[first_zero]
        negative = fibres[target]-1
        assert positive >= 1 and negative >= 1 and target[-2:] == (1, 1)
        intervals.append((elapsed, elapsed+positive))
        elapsed += positive+negative
        one_lengths.append(positive)
        zero_lengths.append(negative)
        state = target
    if state != initial:
        raise ValueError('the supplied relations do not return to the initial run')
    epsilon = 0
    if elapsed % 2 == 0:
        relative = (elapsed//2-(width-1)) % elapsed
        epsilon = int(any(left <= relative < right for left, right in intervals))
    return {'width': width, 'period': elapsed, 'epsilon': epsilon,
            'pulses': (1+epsilon)*elapsed-width+1,
            'positive_runs': len(visited), 'terminal_one_states': sum(one_lengths),
            'maximum_one_run': max(one_lengths), 'maximum_zero_run': max(zero_lengths),
            'work': {'endpoint_rows_counted': len(table)+len(lower_table),
                     'endpoint_queries': 2*len(visited), 'fibre_queries': 2*len(visited),
                     'run_intervals_retained': len(intervals)}}


def literal_run_statistics(width, sweep_limit=2000000):
    """Measure the remaining run-iteration burden; every sweep is charged."""
    if type(width) is not int or width < 1 or sweep_limit < 1:
        raise ValueError('positive width and sweep budget required')
    initial = (1,)*width
    state, previous = list(initial), 0
    positive_runs = terminal_ones = run_length = 0
    maximum = [0, 0]
    for time in range(1, sweep_limit+1):
        bit = state[-1]
        positive_runs += bit == 1 and previous == 0
        terminal_ones += bit
        if bit != previous:
            maximum[previous] = max(maximum[previous], run_length)
            run_length = 0
        run_length += 1
        previous = bit
        _advance(state)
        if tuple(state) == initial:
            maximum[previous] = max(maximum[previous], run_length)
            return {'status': 'complete', 'width': width, 'period': time,
                    'terminal_one_states': terminal_ones, 'positive_runs': positive_runs,
                    'maximum_one_run': maximum[1], 'maximum_zero_run': maximum[0],
                    'run_counter_endpoint_queries': 2*positive_runs if width > 1 else 0,
                    'work': {'physical_sweeps': time,
                             'physical_gate_evaluations': time*(width-1)}}
    return {'status': 'sweep_limit', 'width': width,
            'work': {'physical_sweeps': sweep_limit,
                     'physical_gate_evaluations': sweep_limit*(width-1)}}


def audit(max_width=11):
    rows, previous = [], None
    for n in range(1, max_width+1):
        table, construction = endpoint_table(n)
        counted = count_from_table(n, table)
        runs = count_runs_from_tables(n, table, previous)
        physical = streaming_count(n)
        assert physical['status'] == 'verified'
        assert all(counted[key] == physical[key] for key in ('period', 'epsilon', 'pulses'))
        assert all(runs[key] == counted[key] for key in ('period', 'epsilon', 'pulses'))
        assert runs['terminal_one_states'] == counted['canonical_section_visits']
        rows.append({**counted, 'run_counter': runs, 'relation_constructor_work': construction,
                     'independent_counter': {key: physical[key] for key in
                         ('period', 'epsilon', 'pulses', 'sweep_evaluations')}})
        previous = table
    return {
        'theorem': 'For section input s and next positive terminal-one state y, the return clock equals the number of Catalan states whose next positive terminal-one state is y',
        'rows': rows,
        'larger_run_iteration_controls': [literal_run_statistics(n)
                                          for n in (16, 20, 28, 35, 40, 50)],
        'limitations': [
            'the implemented relation constructor enumerates every Catalan state',
            'no compact full erodible event-relation constructor is supplied',
            'the clock identity applies to section inputs, not arbitrary interior phases',
            'a promised-domain relation must reject false preimages outside that promise before fibre counting is valid',
            'whole terminal runs can be batched, but their number still has no subexponential bound here',
        ],
    }


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    parser.add_argument('--max-width', type=int, default=11)
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(args.max_width), indent=2)+'\n')

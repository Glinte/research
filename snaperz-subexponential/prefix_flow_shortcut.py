"""Construct spurious root circulations with individually valid prefix edges.

The three pieces use different full-state trajectories. Only their first
k coordinates join. No large-width canonical lap is constructed here.
"""

from arithmetic_return_family import inverse_sweep
from canonical_period_bounds import prefix_successors
from sixteen_section import is_catalan
from snaperz import sweep


def root(n):
    return (n,)+(0,)*(n-1)


def small_root_period(width, cap=1000000):
    """Literal, capped construction; its full cost must be charged."""
    if type(width) is not int or width < 1 or type(cap) is not int or cap < 1:
        raise ValueError('positive integer width and cap required')
    initial = state = root(width)
    for steps in range(1, cap+1):
        state = sweep(state)
        if state == initial:
            return steps
    raise TimeoutError('small root-period construction reached its sweep cap')


def shortcut_parameters(n, k, small_period):
    if (type(n) is not int or type(k) is not int or not 1 <= k < n
            or type(small_period) is not int or small_period < 2*k):
        raise ValueError('valid width, proper prefix, and period >= 2k required')
    clock = n+small_period-(k+1)
    return {'width': n, 'prefix_width': k, 'small_width': k+1,
            'supplied_small_period': small_period,
            'middle_sweeps': small_period-2*k,
            'abstract_walk_length': clock,
            'true_period_lower_bound': 2*n-2,
            'certified_shorter_by_elementary_bound': clock < 2*n-2,
            'first_width_certified_spurious': max(k+2, small_period-k+2)}


def build_shortcut(n, k, cap=1000000):
    """Build a certificate with every full-state edge witness supplied.

    Each row's before/after are a real A_n edge. Consecutive rows need
    agree only in their prefix; the mismatched seams are recorded.
    """
    period = small_root_period(k+1, cap)
    parameters = shortcut_parameters(n, k, period)
    rows = []

    def emit(x, stage):
        after = sweep(x)
        rows.append({'stage': stage, 'before': x, 'after': after})
        return after

    current = root(n)
    for _ in range(n-1):
        current = emit(current, 'initial_descent')
    assert current == (1,)*n

    small = (1,)*(k+1)
    tail = root(n-k-1) if n > k+1 else ()
    for _ in range(parameters['middle_sweeps']):
        emit(small+tail, 'small_cycle_with_root_tail')
        small = sweep(small)

    endpoint = root(n)
    for _ in range(k):
        endpoint = inverse_sweep(endpoint)
    assert small[:k] == endpoint[:k]
    for _ in range(k):
        endpoint = emit(endpoint, 'final_inverse_root_segment')
    assert endpoint == root(n)
    seams = [i for i in range(1, len(rows))
             if rows[i-1]['after'] != rows[i]['before']]
    assert len(rows) == parameters['abstract_walk_length']
    return {**parameters, 'edges': rows, 'full_state_seams': seams,
            'construction_work': {
                'small_period_sweeps': period,
                'small_period_gates': period*k,
                'small_middle_sweeps': parameters['middle_sweeps'],
                'small_middle_gates': parameters['middle_sweeps']*k,
                'large_witness_sweeps': len(rows),
                'large_witness_gates': len(rows)*(n-1),
                'large_inverse_sweeps': k,
                'large_inverse_gates': k*(n-1)}}


def verify_shortcut(certificate):
    """Replay literal edges and check the exact prefix circulation."""
    n, k = certificate['width'], certificate['prefix_width']
    period = certificate['supplied_small_period']
    expected = shortcut_parameters(n, k, period)
    if any(certificate[key] != value for key, value in expected.items()):
        raise ValueError('incorrect shortcut parameters')
    if small_root_period(k+1, period) != period:
        raise ValueError('supplied small period is not primitive')
    rows = certificate['edges']
    if len(rows) != expected['abstract_walk_length']:
        raise ValueError('incorrect walk length')
    middle_end = n-1+expected['middle_sweeps']
    small = (1,)*(k+1)
    tail = root(n-k-1) if n > k+1 else ()
    final = root(n)
    for _ in range(k):
        final = inverse_sweep(final)
    root_prefix = root(n)[:k]
    previous, full_previous, root_departures, seams = root_prefix, None, 0, []
    for i, row in enumerate(rows):
        before, after = tuple(row['before']), tuple(row['after'])
        if len(before) != n or not is_catalan(before) or not is_catalan(after):
            raise ValueError('edge witness is not a physical Catalan state')
        if before[:k] != previous:
            raise ValueError('abstract prefix path does not join')
        if sweep(before) != after:
            raise ValueError('edge witness is not an actual sweep')
        if i < n-1:
            expected_before = root(n) if i == 0 else full_previous
            stage = 'initial_descent'
        elif i < middle_end:
            expected_before, stage = small+tail, 'small_cycle_with_root_tail'
            small = sweep(small)
        else:
            expected_before, stage = final, 'final_inverse_root_segment'
            final = after
        if before != expected_before or row['stage'] != stage:
            raise ValueError('edge lacks its canonical/root-append erodibility certificate')
        if after[:k] not in set(prefix_successors(n, before[:k])):
            raise ValueError('edge absent from the independent prefix abstraction')
        root_departures += before[:k] == root_prefix
        if full_previous is not None and full_previous != before:
            seams.append(i)
        previous, full_previous = after[:k], after
    if previous != root_prefix or root_departures != 1:
        raise ValueError('walk must close and have exactly one root departure')
    if seams != certificate['full_state_seams']:
        raise ValueError('incorrect physical-seam record')
    if expected['certified_shorter_by_elementary_bound'] and not seams:
        raise AssertionError('a certified short walk cannot be a physical root lap')
    return {'edge_replays': len(rows), 'large_replay_gates': len(rows)*(n-1),
            'small_period_replay_sweeps': period,
            'small_period_replay_gates': period*k,
            'small_middle_replay_sweeps': expected['middle_sweeps'],
            'small_middle_replay_gates': expected['middle_sweeps']*k,
            'large_inverse_replay_sweeps': k,
            'large_inverse_replay_gates': k*(n-1),
            'root_departures': root_departures, 'full_state_seams': len(seams)}

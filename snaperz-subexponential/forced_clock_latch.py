"""Unit right input captures inverse waiting times; it does not accelerate them.

The normal-form constructor explicitly traverses every first-hit search.
Its stored residual cycle is charged separately from the transient.
"""

from collections import Counter

from arithmetic_return_family import inverse_sweep


def forced_inverse_step(state):
    """K(x) = I(x + e_last), on a nonempty nonnegative word."""
    return inverse_sweep(tuple(state[:-1]) + (state[-1] + 1,))


def first_nonnegative_hit(state, work, limit=2000000):
    """First t>=0 with positive terminal, or an explicitly traversed cycle.

    This is a reference constructor, not an event oracle. Each attempted
    inverse sweep is charged, including the closing sweep of a silent cycle.
    """
    initial = state = tuple(state)
    orbit = []
    while True:
        if state[-1] > 0:
            return len(orbit), state, None
        if orbit and state == initial:
            return None, None, orbit
        if work['inverse_sweeps'] >= limit:
            raise RuntimeError('work limit; no event or normal-form conclusion')
        orbit.append(state)
        work['peak_search_states'] = max(work['peak_search_states'], len(orbit))
        work['peak_search_coordinates'] = max(work['peak_search_coordinates'],
                                              len(orbit)*len(state))
        work['inverse_sweeps'] += 1
        work['inverse_gates'] += len(state)-1
        state = inverse_sweep(state)


def normal_form(state, base=1, limit=2000000):
    """Construct the eventual form of K^t(state || base), for Catalan state.

    All first hits, including time-zero hits, are retained in descending
    active width. Inputs need not be erodible. A residual silent cycle is
    enumerated; no membership or powered-state oracle is supplied.
    """
    state = tuple(state)
    if type(base) is not int or base < 1:
        raise ValueError('positive integer capture-cell value required')
    mass = 0
    for i, value in enumerate(state, 1):
        if type(value) is not int or value < 0:
            raise ValueError('Catalan state required')
        mass += value
        if mass < i:
            raise ValueError('Catalan state required')
    if not state or mass != len(state):
        raise ValueError('nonempty Catalan state required')
    active, capture, elapsed, frozen, hits = state, base, 0, [], []
    work = Counter()
    residual_cycle = [()]
    while active:
        clock, endpoint, cycle = first_nonnegative_hit(active, work, limit)
        if cycle is not None:
            residual_cycle = cycle
            break
        assert endpoint[-1] == 1
        frozen.insert(0, capture + clock)
        hits.append({'width': len(active), 'clock': clock})
        elapsed += clock
        active, capture = endpoint[:-1], 1
    return {'transient': elapsed, 'core_width': len(active),
            'capture_base': capture, 'frozen_suffix': frozen,
            'residual_cycle': residual_cycle, 'hits': hits, 'work': dict(work),
            'stored_cycle_coordinates': sum(map(len, residual_cycle))}


def eventual_state(form, elapsed):
    """Evaluate a supplied, constructed normal form after its transient."""
    if type(elapsed) is not int or elapsed < form['transient']:
        raise ValueError('integer time at or after the transient required')
    offset = elapsed - form['transient']
    cycle = form['residual_cycle']
    prefix = tuple(cycle[offset % len(cycle)])
    return prefix + (form['capture_base'] + offset,) + tuple(form['frozen_suffix'])


def capture_until_latched(state, base=1, limit=2000000):
    """Literal full K trajectory until its capture coordinate first plateaus.

    The plateau certifies its value at every later time, but gives no
    powered full-state endpoint. It takes tau_0(state)+1 literal sweeps.
    """
    state = tuple(state)
    if not state or type(base) is not int or base < 1:
        raise ValueError('nonempty state and positive integer capture value required')
    current = state + (base,)
    for elapsed in range(1, limit+1):
        previous = current[-1]
        current = forced_inverse_step(current)
        if current[-1] == previous:
            return {'clock': elapsed-1, 'captured_value': current[-1],
                    'work': {'forced_sweeps': elapsed,
                             'forced_gates': elapsed*len(state)}}
        assert current[-1] == previous+1
    return {'status': 'work_limit',
            'work': {'forced_sweeps': limit, 'forced_gates': limit*len(state)}}

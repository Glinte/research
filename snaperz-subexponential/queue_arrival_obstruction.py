"""Exact queue witnesses for additive-input and arrival-time obstructions.

Queue work is literal and charged. A work limit is never a termination
decision. The all-width no-deletion certificate uses the proved core and
root-color invariants rather than extrapolating a finite silent trace.
"""

from scalar_counter import _advance
from sixteen_section import is_catalan
from template_synthesis import prefix_color


def queue_run(initial, arrivals=(), limit=2000000, detect_cycle=False):
    """Prepend one at each listed tick, then sweep and delete a final one."""
    initial, arrivals = tuple(initial), tuple(arrivals)
    if not is_catalan(initial):
        raise ValueError('nonempty Catalan initial queue required')
    if (any(type(t) is not int or t < 1 for t in arrivals)
            or tuple(sorted(set(arrivals))) != arrivals
            or type(limit) is not int or limit < 0):
        raise ValueError('increasing positive arrival ticks and nonnegative budget required')
    arrival_set = set(arrivals)
    last_arrival = arrivals[-1] if arrivals else 0
    state, departures, gates = list(initial), [], 0
    seen = {initial: 0} if detect_cycle and not arrivals else {}
    elapsed, status, cycle_length = 0, 'work_limit', None
    for elapsed in range(1, limit+1):
        if elapsed in arrival_set:
            state.insert(0, 1)
        gates += max(0, len(state)-1)
        _advance(state)
        if state and state[-1] == 1:
            state.pop()
            departures.append(elapsed)
        if elapsed >= last_arrival:
            if not state:
                status = 'complete'
                break
            if detect_cycle:
                key = tuple(state)
                if key in seen:
                    status, cycle_length = 'silent_cycle', elapsed-seen[key]
                    break
                seen[key] = elapsed
    result = {'status': status, 'elapsed_ticks': elapsed, 'departures': departures,
              'departure_count': len(departures), 'remaining_state': state,
              'work': {'sweep_ticks': elapsed, 'local_gates': gates,
                       'cycle_states_retained': len(seen)}}
    if cycle_length is not None:
        result['cycle_length'] = cycle_length
    return result


def second_tick_root_certificate(width):
    """After one unforced root tick, prepending one yields a full-width core.

    Its only nonempty balanced prefixes are R_1 and the whole word.
    R_1 is not shielded; chi=1 excludes zero core. The longest shielded
    balanced-prefix theorem therefore forces core=width+1.
    """
    if type(width) is not int or width < 3:
        raise ValueError('integer root width at least three required')
    state = (1, width-1, 1)+(0,)*(width-2)
    mass, contacts = 0, []
    for i, value in enumerate(state, 1):
        mass += value
        if mass == i:
            contacts.append(i)
    assert is_catalan(state) and contacts == [1, width+1]
    assert prefix_color(state[:3]) == 1
    return {'root_width': width, 'post_injection_state': state,
            'balanced_prefix_lengths': contacts, 'chi': 1,
            'certified_core_width': width+1,
            'certified_eventual_departures': 0,
            'certificate_coordinate_reads': len(state)}

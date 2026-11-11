"""Exact canonical counting via synchronized erasure-completion intervals.

This baseline evaluates each interval literally. The smaller query cycle
does not yet reduce elapsed-time work.
"""

from erasure_marginal_clock import natural
from sixteen_section import is_catalan
from snaperz import sweep


def completion(state, sweep_cap):
    """Return A^H(x)x, H(x), and terminal visits, or a bounded partial run."""
    natural(sweep_cap, 'sweep_cap')
    state = tuple(state)
    if not state or not is_catalan(state):
        raise ValueError('a nonempty Catalan state is required')
    source = state
    width = marker = len(state)
    visits = elapsed = 0
    for _ in range(sweep_cap):
        state = sweep(state)
        elapsed += 1
        visits += state[-1]
        marker -= int(state[marker - 1] > 0)
        if not marker:
            break
    result = {'status': 'complete' if not marker else 'sweep_cap',
              'source': source, 'state': state, 'marker_width': marker,
              'terminal_visits': visits,
              'work': {'sweeps': elapsed, 'gates': elapsed * (width - 1),
                       'marker_updates': elapsed}}
    if not marker:
        result['clock'] = elapsed
    return result


def count_completions(width, sweep_cap=2_000_000, retain_jumps=False):
    """Construct the anchor, then count its B cycle within one total budget."""
    natural(width, 'width', 1)
    natural(sweep_cap, 'sweep_cap')
    if type(retain_jumps) is not bool:
        raise ValueError('retain_jumps must be Boolean')
    root = (width,) + (0,) * (width - 1)
    seed = completion(root, sweep_cap)
    used = seed['work']['sweeps']
    cycle_clock = cycle_visits = completed = calls = 0
    jumps = []

    def record(status):
        result = {'status': status, 'width': width,
                  'seed': seed, 'completed_cycle_jumps': completed,
                  'work': {'sweeps': used, 'gates': used * (width - 1),
                           'marker_updates': used, 'completion_calls': 1 + calls,
                           'seed_sweeps': seed['work']['sweeps'],
                           'cycle_sweeps': used - seed['work']['sweeps']}}
        if retain_jumps:
            result['jumps'] = list(jumps)
        return result

    if seed['status'] != 'complete':
        return record('sweep_cap')
    anchor = current = seed['state']
    while used < sweep_cap:
        jump = completion(current, sweep_cap - used)
        calls += 1
        used += jump['work']['sweeps']
        if jump['status'] != 'complete':
            result = record('sweep_cap')
            result['partial_jump'] = jump
            return result
        completed += 1
        cycle_clock += jump['clock']
        cycle_visits += jump['terminal_visits']
        current = jump['state']
        if retain_jumps:
            jumps.append(jump)
        if current == anchor:
            epsilon = cycle_visits % 2 if width >= 2 else 0
            result = record('complete')
            result.update(period=cycle_clock, terminal_visits=cycle_visits,
                          epsilon=epsilon,
                          pulses=(1 + epsilon) * cycle_clock - width + 1)
            assert used == cycle_clock + seed['clock']
            assert completed * width <= cycle_clock
            return result
    return record('sweep_cap')

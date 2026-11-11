"""Paired deletion times and weighted completion assembly on the even sector.

The parity rule needs an erodibility promise. The literal paired-code
extractor has a cap and makes no termination claim when that cap is reached.
"""

from completion_from_code import weighted_power
from erasure_marginal_clock import natural
from local_score_obstruction import sector
from sixteen_section import is_catalan
from snaperz import sweep


def sector_state(state, staggered=False, allow_empty=False):
    state = tuple(state)
    if not state and allow_empty:
        return state
    if not is_catalan(state) or sector(state) not in ((1,) if staggered else (0, 1)):
        raise ValueError('a Catalan state in the required even sector is needed')
    return state


def erasure_parity(state):
    """Return H(x) mod 2 under the promise that x is erodible."""
    return sector_state(state)[0] % 2


def closed_pair_step(state):
    """One K=A^2 step and its terminal-one count, on S_1 or empty."""
    state = sector_state(state, staggered=True, allow_empty=True)
    if not state:
        return (), 0
    middle = sweep(state)
    after = sweep(middle)
    assert sector(after) == 1 and after[-1] == 0
    return after, middle[-1]


def paired_step(state):
    after, _ = closed_pair_step(state)
    deleted = int(after[-2:] == (2, 0))
    return (after[:-2] if deleted else after), deleted


def validate_times(times, sigma):
    if type(sigma) is not int or sigma not in (0, 1):
        raise ValueError('sigma must be zero or one')
    times = tuple(times)
    previous = 0
    for event in times:
        natural(event, 'pair deletion time', 1)
        if event <= previous:
            raise ValueError('pair deletion times must be strictly increasing')
        previous = event
    return times


def decode_pairs(times, sigma=0):
    times = validate_times(times, sigma)
    return tuple(value for event in times
                 for value in (sigma + 2 * event - 1, sigma + 2 * event))


def encode_pairs(code, sigma=0):
    validate_times((), sigma)
    code = tuple(code)
    if len(code) % 2:
        raise ValueError('an even number of deletion times is required')
    if any(type(event) is not int for event in code):
        raise ValueError('integer deletion times are required')
    times = tuple((code[i] - sigma) // 2 for i in range(1, len(code), 2))
    times = validate_times(times, sigma)
    if decode_pairs(times, sigma) != code:
        raise ValueError('the code does not have the required adjacent pairs and phase')
    return times


def paired_code(state, max_pair_steps):
    state = sector_state(state)
    natural(max_pair_steps, 'max_pair_steps')
    sigma = state[0] % 2
    sweeps = gates = 0
    if sigma:
        gates += len(state) - 1
        state = sweep(state)
        sweeps += 1
        assert sector(state) == 1 and state[-1] == 0
    events = []
    elapsed = 0
    while state and elapsed < max_pair_steps:
        gates += 2 * (len(state) - 1)
        state, deleted = paired_step(state)
        sweeps += 2
        elapsed += 1
        if deleted:
            events.append(elapsed)
        assert not state or sector(state) == 1
    result = {'status': 'complete' if not state else 'pair_step_cap',
              'sigma': sigma, 'pair_times': tuple(events),
              'remaining_state': state, 'elapsed_pair_steps': elapsed,
              'work': {'ordinary_sweeps': sweeps, 'gates': gates,
                       'pair_steps': elapsed, 'stored_pair_events': len(events)}}
    if not state:
        result.update(clock=sigma + 2 * elapsed, code=decode_pairs(events, sigma))
    return result


def assemble_pairs(times, sigma=0, sweep_cap=1_000_000):
    times = validate_times(times, sigma)
    natural(sweep_cap, 'sweep_cap')
    if not times and sigma:
        raise ValueError('an empty paired completion has no odd-head phase')
    current = ()
    previous = visits = arrivals = 0
    work = {'ordinary_sweeps': 0, 'gates': 0, 'power_calls': 0,
            'paired_arrivals': 0, 'cycle_skipped_sweeps': 0,
            'empty_wait_sweeps': sigma}
    for event in times:
        gap = event - previous - 1
        power = weighted_power(current, 2 * gap, sweep_cap - work['ordinary_sweeps'])
        work['power_calls'] += 1
        work['ordinary_sweeps'] += power['work']['sweeps']
        for key in ('gates', 'cycle_skipped_sweeps', 'empty_wait_sweeps'):
            work[key] += power['work'][key]
        current = power['state']
        visits += power['terminal_visits']
        if power['status'] != 'complete' or sweep_cap - work['ordinary_sweeps'] < 2:
            return {'status': 'sweep_cap', 'state': current, 'work': work,
                    'completed_paired_arrivals': arrivals}
        source = (2, 0) + current
        current, observed = closed_pair_step(source)
        visits += observed
        work['ordinary_sweeps'] += 2
        work['gates'] += 2 * (len(source) - 1)
        work['paired_arrivals'] += 1
        arrivals += 1
        previous = event
    clock = sigma + 2 * (times[-1] if times else 0)
    assert (work['ordinary_sweeps'] + work['cycle_skipped_sweeps']
            + work['empty_wait_sweeps']) == clock
    return {'status': 'complete', 'state': current, 'clock': clock,
            'terminal_visits': visits, 'work': work}

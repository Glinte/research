"""One-lap completion counting from a prime Catalan source.

Primality means having no proper nonempty balanced prefix. Literal
completion evaluation remains fully charged; no waiting-time shortcut
is supplied here. Foreign orbit counts are not canonical pulse counts.
"""

from erasure_completion_counter import completion
from erasure_marginal_clock import natural
from sixteen_section import is_catalan
from snaperz import sweep


def balanced_prefixes(state):
    state = tuple(state)
    if not is_catalan(state):
        raise ValueError('a nonempty Catalan state is required')
    mass = 0
    cuts = []
    for index, value in enumerate(state, 1):
        mass += value
        if mass == index:
            cuts.append(index)
    return tuple(cuts)


def find_prime(state, sweep_cap):
    """Find a prime on the supplied orbit, charging every sweep and scan."""
    natural(sweep_cap, 'sweep_cap')
    initial = state = tuple(state)
    elapsed = 0
    while True:
        cuts = balanced_prefixes(state)
        if len(cuts) == 1:
            status = 'prime'
            break
        if elapsed and state == initial:
            status = 'no_prime_on_cycle'
            break
        if elapsed == sweep_cap:
            status = 'sweep_cap'
            break
        state = sweep(state)
        elapsed += 1
    return {'status': status, 'source': initial, 'state': state,
            'elapsed_sweeps': elapsed,
            'work': {'sweeps': elapsed, 'gates': elapsed * (len(state) - 1),
                     'prefix_scans': elapsed + 1,
                     'prefix_scan_coordinates': (elapsed + 1) * len(state),
                     'catalan_validation_coordinates': (elapsed + 1) * len(state)}}


def count_prime_cycle(state, sweep_cap=2_000_000, retain_jumps=False):
    """Return a primitive ordinary period and visits from a prime source.

    Successful seed completion certifies the erodible side of the prime
    dichotomy. A cap conveys neither termination nor a period. There is
    no assumption that the source belongs to the canonical orbit.
    """
    state = tuple(state)
    if len(balanced_prefixes(state)) != 1:
        raise ValueError('a prime Catalan source is required')
    natural(sweep_cap, 'sweep_cap')
    if type(retain_jumps) is not bool:
        raise ValueError('retain_jumps must be Boolean')
    seed = completion(state, sweep_cap)
    used = seed['work']['sweeps']
    calls = 1
    anchor = current = seed['state']
    elapsed = visits = steps = 0
    jumps = []

    def record(status):
        result = {'status': status, 'source': state, 'seed': seed,
                  'completed_cycle_jumps': steps,
                  'work': {'sweeps': used, 'gates': used * (len(state) - 1),
                           'completion_calls': calls, 'marker_updates': used,
                           'seed_sweeps': seed['work']['sweeps'],
                           'cycle_sweeps': used - seed['work']['sweeps'],
                           'prime_validation_coordinates': 2 * len(state),
                           'completion_validation_coordinates': calls * len(state)}}
        if retain_jumps:
            result['jumps'] = list(jumps)
        return result

    if seed['status'] != 'complete':
        return record('sweep_cap')
    while used < sweep_cap:
        jump = completion(current, sweep_cap - used)
        calls += 1
        used += jump['work']['sweeps']
        if jump['status'] != 'complete':
            result = record('sweep_cap')
            result['partial_jump'] = jump
            return result
        steps += 1
        elapsed += jump['clock']
        visits += jump['terminal_visits']
        current = jump['state']
        if retain_jumps:
            jumps.append(jump)
        if current == anchor:
            result = record('complete')
            result.update(period=elapsed, terminal_visits=visits,
                          terminal_parity=visits % 2)
            assert used == seed['clock'] + elapsed
            assert steps * len(state) <= elapsed
            return result
    return record('sweep_cap')

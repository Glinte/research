"""Exact erasure dynamics inside the stopped root basin.

Appending a root pile keeps the width fixed while terminal deletions
increase that pile. The construction is linear; literal audits do not
accelerate the represented erasure waits.
"""

from mass_prefix import partial_sweep
from snaperz import sweep
from stopped_embedding import validate_catalan


def pack(prefix, total_width):
    prefix = tuple(prefix)
    if prefix:
        validate_catalan(prefix)
    if type(total_width) is not int or total_width <= len(prefix):
        raise ValueError('total width must exceed the Catalan prefix width')
    pile = total_width - len(prefix)
    return prefix + (pile,) + (0,) * (pile - 1)


def unpack(state):
    state = validate_catalan(state)
    last = max(i for i, value in enumerate(state) if value)
    if state[last] != len(state) - last:
        raise ValueError('a balanced prefix followed by a root pile is required')
    prefix = state[:last]
    if prefix:
        validate_catalan(prefix)
    return prefix


def erase_step(prefix):
    if not prefix:
        return ()
    following = sweep(prefix)
    return following[:-1] if following[-1] == 1 else following


def first_event_from_terminal_oracle(prefix, oracle):
    """Find the first erasure time using a stopped terminal-bit power oracle.

    The prefix is promised erodible. oracle(start,t) must return the last
    coordinate of P^t(start), exactly. Binary search uses at most 2m+1
    queries on width m+1 and horizons of at most 2m+1 bits. This routine
    constructs no fast oracle and reports all queried horizons.
    """
    prefix = validate_catalan(prefix)
    start = pack(prefix, len(prefix) + 1)
    queries = []

    def bit(time):
        value = oracle(start, time)
        if type(value) is not int or value not in (0, 1):
            raise ValueError('the oracle must return an exact bit')
        queries.append(time)
        return value

    lower, upper = 0, 1 << (2 * len(prefix))
    if bit(upper) != 0:
        raise ValueError('the erodibility promise or terminal-bit oracle is invalid')
    while upper - lower > 1:
        middle = (lower + upper) // 2
        if bit(middle):
            lower = middle
        else:
            upper = middle
    return dict(first_event=upper, oracle_calls=len(queries),
                queried_horizons=queries, oracle_width=len(start),
                maximum_horizon_bits=max(queries).bit_length())


def replay_stopped_to_root(start, step_cap=2_000_000):
    """Independent fixed-width stopped replay, retaining no orbit table."""
    start = validate_catalan(start)
    unpack(start)
    if type(step_cap) is not int or step_cap < 1:
        raise ValueError('a positive integer step cap is required')
    width = len(start)
    root = (width,) + (0,) * (width - 1)
    current, events, gates, elapsed = start, [], 0, 0
    if current == root:
        return dict(status='root', absorption_time=0, first_event=None,
                    events=events, endpoint=root, sweeps=0, gates=0)
    for elapsed in range(1, step_cap + 1):
        old_last = max(i for i, value in enumerate(current) if value)
        gates += old_last
        current = partial_sweep(current)
        new_last = max(i for i, value in enumerate(current) if value)
        assert old_last - new_last in (0, 1)
        if new_last < old_last:
            events.append(elapsed)
        if current == root:
            return dict(status='root', absorption_time=elapsed,
                        first_event=events[0], events=events, endpoint=current,
                        sweeps=elapsed, gates=gates)
    return dict(status='step_cap', elapsed=elapsed, events=events,
                endpoint=current, sweeps=elapsed, gates=gates)


def longest_terminal_run(width, sweep_cap=2_000_000):
    """Paid canonical discovery of a long, genuine stopped entrance.

    For width>1 the root has terminal zero, so a terminal-one run cannot
    cross the chosen lap boundary. No circular-run correction is needed.
    """
    if type(width) is not int or width < 2:
        raise ValueError('integer width at least two required')
    root = current = (width,) + (0,) * (width - 1)
    run = best = 0
    source = phase = None
    best_source = best_phase = None
    for t in range(sweep_cap):
        if current[-1]:
            if run == 0:
                source, phase = current, t
            run += 1
            if run > best:
                best, best_source, best_phase = run, source, phase
        else:
            run = 0
        current = sweep(current)
        if current == root:
            return dict(status='returned', width=width, period=t + 1,
                        longest_run=best, source=best_source, phase=best_phase,
                        sweeps=t + 1, gates=(width - 1) * (t + 1))
    return dict(status='step_cap', width=width, sweeps=sweep_cap,
                gates=(width - 1) * sweep_cap)

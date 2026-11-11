"""Explain one long canonical width-69 block using a smaller saved wait.

This instantiates the existing quiet-prefix product rule. It is not a
new subexponential evaluator: the width-42 first-event wait is traversed.
The canonical entrance is independently constructed by the audit.
"""

from snaperz import sweep


SOURCE_42 = (
    6, 1, 1, 1, 1, 1, 1, 0, 0, 0, 2, 0, 2, 0, 0, 0, 4, 0, 0, 0, 2,
    0, 2, 1, 1, 0, 4, 0, 0, 0, 4, 0, 0, 0, 2, 0, 2, 0, 2, 0, 2, 0,
)
COLLAR_14 = (4, 0, 0, 0, 2, 1, 1, 1, 1, 1, 1, 1, 1, 0)


class WorkLimit(Exception):
    """A source computation is incomplete, not a negative conclusion."""


def literal_cycle(initial, cap):
    """Construct a supplied state's whole cycle, charging every sweep."""
    if type(cap) is not int or cap < 1:
        raise ValueError('positive integer cycle budget required')
    initial = tuple(initial)
    current, orbit = initial, []
    for _ in range(cap):
        orbit.append(current)
        current = sweep(current)
        if current == initial:
            return tuple(orbit)
    raise WorkLimit('source cycle budget exhausted')


def suffix_source(cap=100_000):
    tail = literal_cycle((1,)*13, cap)
    if len(tail) <= 58:
        raise AssertionError('the specified controller phase does not exist')
    phases = {x: i for i, x in enumerate(tail)}
    initial = COLLAR_14 + tail[58]
    orbit = literal_cycle(initial, cap)
    last_time, last_phase, excursions = 0, 58, []
    for time in range(1, len(orbit)+1):
        state = orbit[time % len(orbit)]
        phase = phases.get(state[-13:])
        if phase is not None:
            if time-last_time > 1:
                duration = time-last_time
                excursions.append(dict(start=last_time, end=time, duration=duration,
                                       incoming_phase=last_phase, outgoing_phase=phase,
                                       phase_correction=(phase-last_phase-duration) % len(tail)))
            last_time, last_phase = time, phase
    return dict(orbit=orbit, tail_phases=phases, tail_period=len(tail),
                period=len(orbit), excursions=excursions,
                terminal_visits=sum(x[-1] for x in orbit),
                source_sweeps=len(tail)+len(orbit),
                source_gates=12*len(tail)+26*len(orbit))


def shared_wait_block(cap=1_000_000):
    """Construct a product block from the explicit SOURCE_42, without a clock input.

    Keep only the last complete suffix-cycle endpoint while discovering
    the first prefix event. No prefix orbit catalogue is built.
    """
    right = suffix_source(cap)
    current = SOURCE_42
    source_sweeps = 0
    for _ in range(102):
        if source_sweeps == cap:
            raise WorkLimit('prefix source budget exhausted during the shift')
        current = sweep(current)
        source_sweeps += 1
        if current[-1]:
            raise AssertionError('the short source shift crosses a deletion')
    prefix = current
    elapsed = 0
    last_complete, complete_time = prefix, 0
    while True:
        if source_sweeps == cap:
            raise WorkLimit('prefix first-event budget exhausted')
        previous = current
        current = sweep(current)
        source_sweeps += 1
        elapsed += 1
        if current[-1]:
            break
        if elapsed % right['period'] == 0:
            last_complete, complete_time = current, elapsed
    repeats = complete_time // right['period']
    # The endpoint remains a contact throughout the block. At the first
    # unsafe sweep its left argument is one and its right argument positive.
    before_contact = previous + right['orbit'][(elapsed-1) % right['period']]
    normal_exit = complete_time + right['excursions'][0]['end']
    return dict(
        start=prefix+right['orbit'][0], endpoint=last_complete+right['orbit'][0],
        elapsed=complete_time, repetitions=repeats,
        terminal_visits=repeats*right['terminal_visits'],
        terminal_parity=(repeats*right['terminal_visits']) % 2,
        prefix_first_event=elapsed, source_first_event=source_sweeps,
        first_contact_input=before_contact,
        interrupted_normal_exit=normal_exit,
        right_source=right,
        work=dict(prefix_sweeps=source_sweeps, prefix_gates=41*source_sweeps,
                  suffix_and_phase_sweeps=right['source_sweeps'],
                  suffix_and_phase_gates=right['source_gates'],
                  working_prefix_tuples_excluding_source_at_most=4,
                  prefix_orbit_table_constructed=False,
                  stored_suffix_cycle_states=right['period'],
                  stored_tail_cycle_states=right['tail_period'],
                  canonical_entrance_constructed=False))


def direct_segment(initial, duration):
    """Independent audit path; includes input bits and excludes the endpoint."""
    current, terminal = tuple(initial), 0
    for _ in range(duration):
        terminal += current[-1]
        current = sweep(current)
    return current, terminal

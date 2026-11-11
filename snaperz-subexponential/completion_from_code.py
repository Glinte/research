"""Weighted completion assembly from deletion times and smaller powers.

Literal erasure constructs every input code. Its cost is reported separately
from the accelerated, constant-state cycle evaluation of the closed suffix.
"""

from erasure_marginal_clock import natural
from sixteen_section import is_catalan
from snaperz import sweep


def catalan(state, allow_empty=False):
    state = tuple(state)
    if not state and allow_empty:
        return state
    if not state or not is_catalan(state):
        raise ValueError('a nonempty Catalan state is required')
    return state


def deletion_code(state, sweep_cap):
    state = catalan(state)
    natural(sweep_cap, 'sweep_cap')
    events = []
    elapsed = gates = 0
    while state and elapsed < sweep_cap:
        gates += len(state) - 1
        state = sweep(state)
        elapsed += 1
        if state[-1] == 1:
            state = state[:-1]
            events.append(elapsed)
    return {'status': 'complete' if not state else 'sweep_cap',
            'events': tuple(events), 'remaining_state': state,
            'work': {'sweeps': elapsed, 'gates': gates,
                     'event_coordinates': len(events)}}


def weighted_power(state, steps, sweep_cap):
    state = catalan(state, allow_empty=True)
    natural(steps, 'steps')
    natural(sweep_cap, 'sweep_cap')
    source = state
    elapsed = visits = literal = skipped = 0
    period = period_visits = None
    if not state:
        elapsed = steps
    while elapsed < steps and literal < sweep_cap:
        state = sweep(state)
        elapsed += 1
        literal += 1
        visits += state[-1]
        if period is None and state == source:
            period, period_visits = elapsed, visits
            copies = (steps - elapsed) // period
            skipped = copies * period
            elapsed += skipped
            visits += copies * period_visits
    return {'status': 'complete' if elapsed == steps else 'sweep_cap',
            'source': source, 'state': state, 'requested_steps': steps,
            'represented_steps': elapsed, 'terminal_visits': visits,
            'observed_period': period, 'observed_period_visits': period_visits,
            'work': {'sweeps': literal, 'gates': literal * max(0, len(state) - 1),
                     'cycle_skipped_sweeps': skipped,
                     'empty_wait_sweeps': steps if not source else 0}}


def assemble_code(code, sweep_cap, retain_powers=False):
    code = tuple(code)
    natural(sweep_cap, 'sweep_cap')
    if type(retain_powers) is not bool:
        raise ValueError('retain_powers must be Boolean')
    previous = 0
    for event in code:
        natural(event, 'deletion time', 1)
        if event <= previous:
            raise ValueError('strictly increasing deletion times are required')
        previous = event
    state = ()
    previous = visits = processed = 0
    rows = []
    work = {'sweeps': 0, 'gates': 0, 'power_calls': 0, 'power_sweeps': 0,
            'arrival_sweeps': 0, 'cycle_skipped_sweeps': 0,
            'empty_wait_sweeps': 0, 'input_event_coordinates': len(code)}

    def record(status):
        result = {'status': status, 'state': state,
                  'processed_arrivals': processed, 'work': dict(work)}
        if retain_powers:
            result['powers'] = list(rows)
        if status == 'complete':
            result.update(clock=code[-1] if code else 0, terminal_visits=visits)
        else:
            result['partial_terminal_visits'] = visits
        return result

    for event in code:
        gap = event - previous - 1
        power = weighted_power(state, gap, sweep_cap - work['sweeps'])
        work['power_calls'] += 1
        work['power_sweeps'] += power['work']['sweeps']
        for key in ('sweeps', 'gates', 'cycle_skipped_sweeps', 'empty_wait_sweeps'):
            work[key] += power['work'][key]
        state = power['state']
        visits += power['terminal_visits']
        if retain_powers:
            rows.append({'arrival_time': event, 'suffix_width': processed, 'power': power})
        if power['status'] != 'complete' or work['sweeps'] == sweep_cap:
            return record('sweep_cap')
        work['gates'] += len(state)
        state = sweep((1,) + state)
        work['sweeps'] += 1
        work['arrival_sweeps'] += 1
        visits += state[-1]
        processed += 1
        previous = event
    return record('complete')


def completion_from_code(state, erasure_sweep_cap, assembly_sweep_cap,
                         retain_powers=False):
    state = catalan(state)
    natural(assembly_sweep_cap, 'assembly_sweep_cap')
    extracted = deletion_code(state, erasure_sweep_cap)
    result = {'source': state, 'code_construction': extracted}
    if extracted['status'] != 'complete':
        result['status'] = 'erasure_sweep_cap'
        return result
    assembled = assemble_code(extracted['events'], assembly_sweep_cap, retain_powers)
    result['assembly'] = assembled
    if assembled['status'] != 'complete':
        result['status'] = 'assembly_sweep_cap'
        return result
    result.update(status='complete', state=assembled['state'],
                  clock=assembled['clock'], terminal_visits=assembled['terminal_visits'])
    return result


def count_from_codes(width, erasure_sweep_cap=2_000_000,
                     assembly_sweep_cap=1_000_000, retain_jumps=False):
    natural(width, 'width', 1)
    natural(erasure_sweep_cap, 'erasure_sweep_cap')
    natural(assembly_sweep_cap, 'assembly_sweep_cap')
    if type(retain_jumps) is not bool:
        raise ValueError('retain_jumps must be Boolean')
    work = {'erasure_sweeps': 0, 'erasure_gates': 0, 'assembly_sweeps': 0,
            'assembly_gates': 0, 'completion_queries': 0,
            'code_coordinates': 0, 'cycle_skipped_sweeps': 0,
            'empty_wait_sweeps': 0}
    jumps = []
    cycle_clock = visits = completed = 0

    def query(state):
        result = completion_from_code(
            state, erasure_sweep_cap - work['erasure_sweeps'],
            assembly_sweep_cap - work['assembly_sweeps'])
        work['completion_queries'] += 1
        erasure = result['code_construction']['work']
        work['erasure_sweeps'] += erasure['sweeps']
        work['erasure_gates'] += erasure['gates']
        work['code_coordinates'] += erasure['event_coordinates']
        if 'assembly' in result:
            assembly = result['assembly']['work']
            work['assembly_sweeps'] += assembly['sweeps']
            work['assembly_gates'] += assembly['gates']
            for key in ('cycle_skipped_sweeps', 'empty_wait_sweeps'):
                work[key] += assembly[key]
        return result

    seed = query((width,) + (0,) * (width - 1))

    def record(status, failure=None):
        result = {'status': status, 'width': width, 'seed': seed,
                  'completed_cycle_jumps': completed, 'work': dict(work)}
        if retain_jumps:
            result['jumps'] = list(jumps)
        if failure is not None:
            result['incomplete_query'] = failure
        return result

    if seed['status'] != 'complete':
        return record(seed['status'])
    anchor = current = seed['state']
    while True:
        jump = query(current)
        if jump['status'] != 'complete':
            return record(jump['status'], jump)
        completed += 1
        cycle_clock += jump['clock']
        visits += jump['terminal_visits']
        current = jump['state']
        if retain_jumps:
            jumps.append(jump)
        if current == anchor:
            epsilon = visits % 2 if width >= 2 else 0
            result = record('complete')
            result.update(period=cycle_clock, terminal_visits=visits, epsilon=epsilon,
                          pulses=(1 + epsilon) * cycle_clock - width + 1)
            assert work['erasure_sweeps'] == cycle_clock + seed['clock']
            return result

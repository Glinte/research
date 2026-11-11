"""A nonnegative period readout from erasure delays.

The discovery evaluator still traverses the ordinary cycle and pays for
all prefix erasures. Sparse positive output is not a construction bound.
"""

from arithmetic_return_family import inverse_sweep
from eroding_prefix import ErasureClassifier, ErasureLimit, erase_step
from sixteen_section import is_catalan
from snaperz import sweep


def natural(value, name, minimum=0):
    if type(value) is not int or value < minimum:
        raise ValueError(f'{name} must be an integer >= {minimum}')


def clock(classifier, state):
    core, time = classifier.classify(state)
    if core:
        raise ValueError('an erodible state is required')
    return time


def marginal(classifier, state):
    state = tuple(state)
    if not state or not is_catalan(state):
        raise ValueError('a nonempty Catalan state is required')
    time = clock(classifier, state)
    return time - clock(classifier, state[:-1]) if state[-1] == 1 else 0


def universal_eroder(width):
    natural(width, 'width')
    state = ()
    for _ in range(width):
        state = inverse_sweep(state + (1,))
    return state


def distinguished_state(width):
    natural(width, 'width', 1)
    return universal_eroder(width - 1) + (1,)


def residual(classifier, state, sweep_cap):
    natural(sweep_cap, 'sweep_cap')
    state = tuple(state)
    if not state or not is_catalan(state) or state[-1] != 1:
        raise ValueError('a terminal-one Catalan state is required')
    time = clock(classifier, state[:-1])
    if time > sweep_cap:
        raise ErasureLimit('residual construction exceeds the supplied sweep cap')
    gates = 0
    for _ in range(time):
        gates += len(state) - 1
        state = erase_step(state)
    return {'state': state, 'elapsed_sweeps': time, 'gate_evaluations': gates}


def discover_canonical(width, sweep_cap=2_000_000, state_cap=800_000):
    """A charged diagnostic constructor; incomplete records contain no count."""
    natural(width, 'width', 1)
    natural(sweep_cap, 'sweep_cap')
    natural(state_cap, 'state_cap', 1)
    classifier = ErasureClassifier(state_cap)
    start = current = source = (1,) * width
    elapsed = gap = section_index = source_phase = 0
    positive = []

    def record(status):
        return {'status': status, 'width': width,
                'positive_events': positive,
                'partial_weight_sum': sum(row['weight'] for row in positive),
                'work': {'ordinary_sweeps': elapsed,
                         'ordinary_gates': elapsed * (width - 1),
                         'erasure': classifier.statistics()}}

    try:
        initial_prefix_clock = previous = clock(classifier, start[:-1])
        while elapsed < sweep_cap:
            current = sweep(current)
            elapsed += 1
            gap += 1
            if current[-1] == 1:
                following = clock(classifier, current[:-1])
                weight = gap + following - previous
                assert weight >= 0
                if weight:
                    positive.append({'phase_from_all_ones': source_phase,
                                     'section_index': section_index,
                                     'state': source, 'weight': weight,
                                     'state_erasure_time': gap + following,
                                     'prefix_erasure_time': previous,
                                     'next_section_gap': gap,
                                     'next_prefix_erasure_time': following})
                source = current
                source_phase = elapsed
                previous = following
                section_index += 1
                gap = 0
            if current == start:
                period = sum(row['weight'] for row in positive)
                assert period == elapsed and positive
                for index, row in enumerate(positive):
                    following = positive[(index + 1) % len(positive)]
                    row['next_positive_index'] = (index + 1) % len(positive)
                    row['terminal_returns_to_next_positive'] = (
                        (following['section_index'] - row['section_index'])
                        % section_index or section_index)
                    row['physical_sweeps_to_next_positive'] = (
                        (following['phase_from_all_ones'] - row['phase_from_all_ones'])
                        % period or period)
                assert sum(r['terminal_returns_to_next_positive'] for r in positive) == section_index
                root_event = distinguished_state(width)
                matches = [i for i, row in enumerate(positive) if row['state'] == root_event]
                assert len(matches) == 1
                root_weight = (1 if width == 1 else width - 1 + initial_prefix_clock)
                assert positive[matches[0]]['weight'] == root_weight
                parity = (sum(row['terminal_returns_to_next_positive'] for row in positive)
                          % 2 if width >= 2 else 0)
                result = record('complete')
                result.update(period=period, terminal_visits=section_index,
                              epsilon=parity, pulses=(1 + parity) * period - width + 1,
                              positive_count=len(positive), root_contribution=root_weight,
                              period_excess=period - root_weight,
                              distinguished_event_index=matches[0])
                result['work']['distinguished_constructor_gates'] = (width - 1) * (width - 2) // 2
                return result
        return record('sweep_cap')
    except ErasureLimit:
        return record('erasure_state_cap')

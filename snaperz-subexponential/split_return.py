"""Complete weighted K=A^-1 F returns from two ordinary orbit summaries.

Only split inputs can have two smaller ordinary factors. At R_n the
first factor still has width n and period p_n; no acceleration is claimed.
"""

from math import lcm

from arithmetic_return_family import inverse_sweep
from gate_group import validate_state
from recursive_invariant_obstruction import leading_one_return
from snaperz import sweep


def split_first_prime(state):
    state = validate_state(state)
    mass = 0
    for size, value in enumerate(state, 1):
        mass += value
        if mass == size:
            break
    first = ((1,) if size == 1 else
             (1, state[0] - 1) + state[1:size - 1])
    return first, state[size:]


def join_section(first, second):
    first = validate_state(first)
    second = validate_state(second) if second else ()
    if first[0] != 1:
        raise ValueError('the first factor must be in its leading-one section')
    prime = ((1,) if len(first) == 1 else
             (first[1] + 1,) + first[2:] + (0,))
    return prime + second


def literal_k(state):
    """Independent original-operator definition, used only for validation."""
    state = validate_state(state)
    return inverse_sweep(leading_one_return(state)[0])


def product_step(state):
    """Literal product return with clock and complete terminal trace.

    This routine validates one step. The long-cycle counter below uses
    gcd/lcm aggregation instead of iterating it.
    """
    first, second = split_first_prime(state)
    duration, trace = state[0], []
    for elapsed in range(duration):
        assert elapsed == 0 or first[0] != 1
        trace.append((second if second else first)[-1])
        first, second = sweep(first), sweep(second)
    assert first[0] == 1
    return join_section(first, second), duration, tuple(trace)


def count_product_return(state, max_sweeps=1_000_000):
    """Pay for both ordinary factors, then aggregate the entire K cycle.

    A cap reports incomplete work, with no estimated period or parity.
    """
    state = validate_state(state)
    if type(max_sweeps) is not int or max_sweeps < 1:
        raise ValueError('positive integer source-sweep budget required')
    first, second = split_first_prime(state)
    work = dict(source_sweeps=0, source_gates=0, factors_completed=0,
                k_steps_evaluated=0, input_coordinates=len(state), lcm_evaluations=0)

    def orbit(initial):
        if not initial:
            return dict(width=0, period=1, head_one_visits=0, terminal_one_visits=0)
        current = initial
        period = heads = terminal = 0
        while True:
            if work['source_sweeps'] == max_sweeps:
                return None
            heads += current[0] == 1
            terminal += current[-1]
            current = sweep(current)
            period += 1
            work['source_sweeps'] += 1
            work['source_gates'] += len(initial) - 1
            if current == initial:
                work['factors_completed'] += 1
                return dict(width=len(initial), period=period, head_one_visits=heads,
                            terminal_one_visits=terminal)

    summaries = []
    for component in (first, second):
        result = orbit(component)
        if result is None:
            return dict(status='source_sweep_limit', width=len(state),
                        factor_widths=[len(first), len(second)],
                        completed_factor_summaries=summaries, statistics=work)
        summaries.append(result)
    left, right = summaries
    clock = lcm(left['period'], right['period'])
    work['lcm_evaluations'] += 1
    visits = (right['terminal_one_visits'] * (clock // right['period'])
              if second else left['terminal_one_visits'])
    return dict(status='complete', width=len(state), factor_widths=[len(first), len(second)],
                factor_summaries=summaries,
                k_period=left['head_one_visits'] * (clock // left['period']),
                weighted_period=clock, terminal_visits=visits, terminal_parity=visits % 2,
                statistics=work)

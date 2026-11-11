"""Constant-overhead embeddings of ordinary dynamics into stopped dynamics.

The buffer certificates are finite constants, independent of the embedded
width and period. Literal orbit counting below is audit code, not a fast
algorithm for stopped runs or canonical periods.
"""

from math import gcd, lcm

from mass_prefix import partial_sweep
from snaperz import sweep


BUFFERS = {
    4: (1, 3, 1, 1, 0),
    11: (1, 2, 3, 1, 0, 0),
}


def validate_catalan(state):
    state = tuple(state)
    if not state:
        raise ValueError('nonempty Catalan state required')
    mass = 0
    for i, value in enumerate(state, 1):
        if type(value) is not int or value < 0:
            raise ValueError('nonnegative integer occupancies required')
        mass += value
        if mass < i:
            raise ValueError('Catalan prefix inequality failed')
    if mass != len(state):
        raise ValueError('mass must equal width')
    return state


def certify_buffers():
    """Construct and verify both constant cycles: 15 sweeps, 71 gates."""
    result = {}
    for period, start in BUFFERS.items():
        current, cycle = start, []
        while current not in cycle:
            assert sum(current) == len(current) + 1
            assert current[-1] == 0
            assert all(sum(current[:i]) >= i for i in range(1, len(current) + 1))
            cycle.append(current)
            current = sweep(current)
        assert current == start and len(cycle) == period
        result[period] = dict(states=tuple(cycle), sweeps=period,
                              gates=period * (len(start) - 1))
    return result


def embed(state, buffer_period=4, phase=0):
    """Return q_phase || state || (0,1), a Catalan state of width n+7/8."""
    state = validate_catalan(state)
    if buffer_period not in BUFFERS or type(phase) is not int:
        raise ValueError('a certified buffer period and integer phase are required')
    buffer = BUFFERS[buffer_period]
    for _ in range(phase % buffer_period):
        buffer = sweep(buffer)
    return buffer + state + (0, 1)


def inner_state(embedded, buffer_period=4):
    width = len(BUFFERS[buffer_period])
    if len(embedded) < width + 3:
        raise ValueError('embedded state is too short')
    return tuple(embedded[width:-2])


def recover_count(width, period4, period11, inner_parity11):
    """Decode two supplied primitive stopped periods and one inner parity.

    Consistency checks do not prove that these are the true oracle outputs.
    The reduction proves p=gcd(lcm(p,4),lcm(p,11)); the odd buffer preserves
    the inner visit parity. The outer terminal coordinate is not that bit.
    """
    if any(type(v) is not int or v < 1 for v in (width, period4, period11)):
        raise ValueError('positive integer width and periods required')
    if type(inner_parity11) is not int or inner_parity11 not in (0, 1):
        raise ValueError('a parity bit is required')
    period = gcd(period4, period11)
    if lcm(period, 4) != period4 or lcm(period, 11) != period11:
        raise ValueError('periods are inconsistent with the two buffer factors')
    epsilon = inner_parity11 if width > 1 else 0
    return dict(period=period, epsilon=epsilon,
                pulses=(1 + epsilon) * period - width + 1)


def literal_stopped_cycle(start, observable, step_cap=5_000_000):
    """Audit one cycle from the supplied state, with an explicit work cap.

    Arbitrary stopped inputs may be transient, so failure to return is
    reported as a cap, never interpreted as an infinite period.
    """
    start = validate_catalan(start)
    if type(observable) is not int or not 0 <= observable < len(start):
        raise ValueError('an observed coordinate index is required')
    if type(step_cap) is not int or step_cap < 1:
        raise ValueError('positive integer step cap required')
    current, visits, gates = start, 0, 0
    for elapsed in range(1, step_cap + 1):
        visits += current[observable]
        gates += max(i for i, value in enumerate(current) if value)
        current = partial_sweep(current)
        if current == start:
            return dict(status='returned', period=elapsed, observed_sum=visits,
                        observed_parity=visits % 2, sweeps=elapsed, gates=gates)
    return dict(status='step_cap', elapsed=step_cap, endpoint=current,
                observed_sum=visits, sweeps=step_cap, gates=gates)

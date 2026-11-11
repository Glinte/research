"""Constant-prefix reductions from ordinary sweeps to the exchange map.

The constructors are cheap; the reference counters still execute the full
embedded cycles. A supplied exchange-power oracle is not implemented here.
"""

from math import gcd, lcm

from snaperz import sweep


PREFIXES = {2: (2, 1, 0), 3: (3, 2, 1, 0, 0, 0)}


def embed(state, stride):
    if type(stride) is not int or stride not in PREFIXES:
        raise ValueError('certified stride two or three required')
    state = tuple(state)
    mass = 0
    for i, a in enumerate(state, 1):
        if type(a) is not int or a < 0:
            raise ValueError('Catalan state required')
        mass += a
        if mass < i:
            raise ValueError('Catalan state required')
    if mass != len(state):
        raise ValueError('Catalan state required')
    return PREFIXES[stride] + state


def strip(state, stride):
    if type(stride) is not int or stride not in PREFIXES:
        raise ValueError('certified stride two or three required')
    prefix = PREFIXES[stride]
    state = tuple(state)
    if state[:len(prefix)] != prefix:
        raise ValueError('state is outside the certified exchange section')
    return state[len(prefix):]


def ordinary_power_via_exchange(state, exponent, exchange_power):
    """One oracle call, plus at most one sweep; no fast oracle is supplied."""
    if type(exponent) is not int or exponent < 0:
        raise ValueError('nonnegative integer exponent required')
    lifted = embed(state, 2)
    endpoint = strip(exchange_power(lifted, exponent // 2), 2)
    return sweep(endpoint) if exponent % 2 else endpoint


def literal_exchange_step(lifted, stride):
    """Evaluate the exchange's actual injection sweeps and terminal trace.

    The trace samples the input to each internal sweep. The lifted suffix
    follows A once per such sweep, with the fixed prefix returning at the end.
    """
    suffix = strip(lifted, stride)
    current = (0,) + tuple(lifted[1:])
    trace = []
    for _ in range(stride):
        current = (current[0] + 1,) + current[1:]
        trace.append(current[-1] if suffix else 0)
        current = sweep(current)
    strip(current, stride)
    return current, tuple(trace)


def literal_period(width, stride, max_calls=100000):
    """Reference orbit traversal, with every injection sweep charged."""
    if type(width) is not int or width < 1 or type(max_calls) is not int or max_calls < 1:
        raise ValueError('positive width and call budget required')
    root = (width,) + (0,) * (width - 1)
    start = current = embed(root, stride)
    visits = 0
    for calls in range(1, max_calls + 1):
        current, trace = literal_exchange_step(current, stride)
        visits += sum(trace)
        if current == start:
            status = 'complete'
            break
    else:
        status = 'call_budget'
    return dict(status=status, source_width=width, exchange_width=len(start), stride=stride,
                period=calls if status == 'complete' else None, calls=calls,
                terminal_visits=visits, terminal_parity=visits % 2,
                injection_sweeps=stride * calls,
                local_gates=stride * calls * (len(start) - 1), endpoint=current)


def recover_count(width, period_two, period_three, parity_three):
    """Readout conditional on correct periods and the three-stride parity."""
    if (type(width) is not int or width < 1
            or any(type(p) is not int or p < 1 for p in (period_two, period_three))
            or type(parity_three) is not int or parity_three not in (0, 1)):
        raise ValueError('positive width/periods and a parity bit required')
    period = lcm(period_two, period_three)
    if (period_two != period // gcd(period, 2)
            or period_three != period // gcd(period, 3)):
        raise ValueError('periods do not satisfy the reduction identities')
    if width == 1:
        if (period_two, period_three, parity_three) != (1, 1, 1):
            raise ValueError('inconsistent width-one control')
        return dict(period=1, epsilon=0, pulses=1)
    return dict(period=period, epsilon=parity_three,
                pulses=(1 + parity_three) * period - width + 1)

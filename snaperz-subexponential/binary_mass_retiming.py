"""Particle retiming with polynomial cost in binary-encoded mass.

Use D(a,z)=J^a(0,Dz). At most width-1 injections are needed explicitly;
subsequent injections add directly to the final coordinate.
"""

from collections import Counter

from snaperz import sweep


def _word(state):
    x = tuple(state)
    if any(type(a) is not int or a < 0 for a in x):
        raise ValueError('nonnegative integer occupancies required')
    return x


def _inject_power(x, count, work):
    explicit = min(count, len(x) - 1)
    for _ in range(explicit):
        x = sweep((x[0] + 1,) + x[1:])
    omitted = count - explicit
    if omitted:
        x = x[:-1] + (x[-1] + omitted,)
        work['arithmetic_tail_additions'] += 1
    work['injection_sweeps'] += explicit
    work['retiming_gate_evaluations'] += explicit * (len(x) - 1)
    work['omitted_injections'] += omitted
    return x


def injection_power(state, count, work=None):
    """Exact J^count on a nonempty word, with count encoded in binary."""
    x = _word(state)
    if not x or type(count) is not int or count < 0:
        raise ValueError('a nonempty word and nonnegative integer count are required')
    return _inject_power(x, count, Counter() if work is None else work)


def retiming_word_fast(state, work=None):
    """Exact D in O(N^3) additions/comparisons on O(log(M+N))-bit integers.

    On a Catalan word, total mass N reduces the gate bound to O(N^2).
    This computes one involution, not a long ordinary sweep power.
    """
    x = _word(state)
    work = Counter() if work is None else work
    work['retiming_input_coordinates'] += len(x)
    if sum(x) <= 1:
        return x
    result = ()
    for a in reversed(x):
        result = _inject_power((0,) + result, a, work)
        work['retiming_layers'] += 1
    return result


def creation_gate_count(state):
    """Exact local-gate count used by retiming_word_fast on this input."""
    x = _word(state)
    if sum(x) <= 1:
        return 0
    return sum(min(a, len(x) - i - 1) * (len(x) - i - 1) for i, a in enumerate(x))

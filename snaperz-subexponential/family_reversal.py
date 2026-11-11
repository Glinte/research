"""Parameter-dependent reversors and an exact half-lap canonical counter.

The counter still traverses half the induced orbit. It is not a
subexponential algorithm; reflection construction is charged on every step.
"""

from collections import Counter

from arithmetic_return_family import (CANONICAL_FAMILIES, decode_canonical,
                                     inverse_sweep, tail_power)
from crossing_duality import catalan, retiming_word
from binary_mass_retiming import retiming_word_fast
from snaperz import sweep


def tail_reflection(state, work=None, *, retiming_method='diagonal'):
    """B(a,z)=(a,D(z)); preserves C_n and the head."""
    x = catalan(state)
    if retiming_method not in ('diagonal', 'creation'):
        raise ValueError('retiming method must be diagonal or creation')
    transform = retiming_word if retiming_method == 'diagonal' else retiming_word_fast
    return (x[0],) + transform(x[1:], work)


def family_reflection(state, d, work=None, *, retiming_method='diagonal'):
    """C_d=P^d B, an involution reversing every F_(d,q).

    The integer d may be negative. Its power costs |d| literal tail
    sweeps; binary d does not receive a free fast-forward operation.
    """
    if type(d) is not int:
        raise ValueError('integer tail exponent required')
    x = tail_reflection(state, work, retiming_method=retiming_method)
    tail = x[1:]
    if len(tail) > 1:
        action = sweep if d >= 0 else inverse_sweep
        for _ in range(abs(d)):
            tail = action(tail)
        if work is not None:
            work['reflection_tail_sweeps'] += abs(d)
            work['reflection_tail_gates'] += abs(d) * (len(tail) - 1)
    return (x[0],) + tail


def section_lift(reduced, removed):
    x = catalan(reduced)
    if type(removed) is not int or removed < 0:
        raise ValueError('nonnegative integer section depth required')
    return (x[0] + removed,) + (0,) * removed + x[1:]


def normalize_section(state, removed, work=None):
    """Delete the zero prefix and conjugate by P^removed."""
    x = catalan(state)
    if (type(removed) is not int or not 0 <= removed < len(x)
            or x[0] <= removed or any(x[1:removed + 1])):
        raise ValueError('state must belong to the requested zero-prefix section')
    return tail_power((x[0] - removed,) + x[removed + 1:], removed, work)


def half_lap_count(width, removed=16, max_steps=100000, *, retiming_method='diagonal'):
    """Exact canonical period and pulses from a reflection-fixed endpoint/edge.

    The returned completed certificate includes a short inverse midpoint
    reconstruction. A step cap is explicit and never produces a count.
    """
    if (type(width) is not int or type(removed) is not int
            or removed not in CANONICAL_FAMILIES or width <= removed
            or type(max_steps) is not int or max_steps < 1
            or retiming_method not in ('diagonal', 'creation')):
        raise ValueError('certified prefix, larger width and positive step cap required')
    family = CANONICAL_FAMILIES[removed]
    size = width - removed
    root = (size,) + (0,) * (size - 1)
    x, elapsed = root, 0
    forward, reflection, readout = Counter(), Counter(), Counter()
    for steps in range(1, max_steps + 1):
        y, duration = family.step(x, forward)
        elapsed += duration
        cy = family_reflection(y, family.d, reflection, retiming_method=retiming_method)
        if cy == x:
            family_period = 2 * steps - 1
            period = 2 * elapsed - (size + family.constant)
            kind = 'fixed_edge'
            break
        if cy == y:
            family_period = 2 * steps
            period = 2 * elapsed + y[0] - size
            kind = 'fixed_vertex'
            break
        x = y
    else:
        return dict(status='step_limit', width=width, removed=removed,
                    executed_family_steps=max_steps, elapsed_sweeps=elapsed,
                    forward_work=dict(forward), reflection_work=dict(reflection))
    epsilon, midpoint, rewind = 0, None, 0
    if period % 2 == 0:
        rewind = elapsed - period // 2
        assert 0 <= rewind <= (size + family.constant) // 2
        midpoint = decode_canonical(y, removed, readout)
        for _ in range(rewind):
            midpoint = inverse_sweep(midpoint)
        readout['midpoint_inverse_sweeps'] += rewind
        readout['gate_evaluations'] += rewind * (width - 1)
        epsilon = midpoint[-1]
    total_gates = (forward['gate_evaluations'] + reflection['inverse_gates']
                   + reflection['retiming_gate_evaluations']
                   + reflection['reflection_tail_gates'] + readout['gate_evaluations'])
    return dict(status='complete', width=width, removed=removed,
                family=[family.d, family.q], dimension=size,
                family_period=family_period, executed_family_steps=steps,
                meeting=kind, endpoint=y, elapsed_sweeps=elapsed,
                period=period, epsilon=epsilon,
                pulses=(1 + epsilon) * period - width + 1,
                midpoint=midpoint, midpoint_rewind=rewind,
                forward_work=dict(forward), reflection_work=dict(reflection),
                readout_work=dict(readout), total_gate_evaluations=total_gates)

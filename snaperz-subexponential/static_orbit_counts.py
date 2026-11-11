"""Recover the pulse count from two cardinalities of the canonical orbit.

The terminal-section parity replaces midpoint reconstruction. A fast
constructor for the canonical membership predicate is still required.
"""

import time

from scalar_counter import _advance
from snaperz import catalan_number


def pulse_count_from_orbit_counts(width, period, terminal_one_states):
    """The supplied counts must describe exactly the canonical root orbit."""
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')
    if (type(period) is not int or type(terminal_one_states) is not int
            or not 1 <= terminal_one_states <= period <= catalan_number(width)):
        raise ValueError('invalid orbit cardinalities')
    epsilon = 0 if width == 1 else terminal_one_states % 2
    if period % 2 and epsilon:
        raise ValueError('odd canonical periods have even terminal-section size')
    return {'period': period, 'epsilon': epsilon,
            'pulses': (1+epsilon)*period-width+1}


def streaming_static_count(width, timeout=None):
    """One literal lap with constant state storage and no midpoint replay.

    This realizes the parity saving, not a subexponential algorithm.
    """
    if type(width) is not int or width < 1 or (timeout is not None and timeout <= 0):
        raise ValueError('positive integer width and positive timeout required')
    started = time.monotonic()
    state = [width]+[0]*(width-1)
    period, terminal_count = 0, 0
    while True:
        if (timeout is not None and period % 256 == 0
                and time.monotonic()-started > timeout):
            result = {'status': 'time_limit'}
            break
        terminal_count += state[-1]
        _advance(state)
        period += 1
        if state[0] == width:
            result = {'status': 'verified',
                      **pulse_count_from_orbit_counts(width, period, terminal_count),
                      'terminal_one_states': terminal_count}
            break
    return {**result, 'width': width, 'sweep_evaluations': period,
            'gate_evaluations': period*(width-1),
            'elapsed_seconds': time.monotonic()-started}

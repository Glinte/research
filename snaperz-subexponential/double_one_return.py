"""Exact double-leading-one section, conjugate to the existing F_(3,1).

The map, clock and terminal-one observations are exact at binary mass.
This adapter is not a new reduction of the retained F_(3,1) computation.
"""

from collections import Counter

from arithmetic_return_family import exchange, inverse_sweep
from binary_exchange_inverse import positive_word
from four_cell_dynamics import ordinary, section_prefix, section_return


def double_one_return(state, work=None):
    """First return from (1,1,y), y positive-headed; return a full summary."""
    y = positive_word(state)
    work = Counter() if work is None else work
    z = (1,) + y
    elapsed = visits = 0
    for _ in range(2):
        duration = z[0] + 1
        visits += section_prefix(z, duration, work)
        z, step = section_return(z, work)
        elapsed += step
    if z[0] != 1:
        raise AssertionError('two head-one returns did not close the section')
    return dict(endpoint=(1,) + z, reduced=z[1:], elapsed=elapsed,
                terminal_visits=visits, terminal_parity=visits % 2,
                head_one_returns=2)


def two_zero_phase(state, work=None):
    """Short phase Q(v)->(1,1,E(v)), with its exact terminal-one count.

    Q(a,z)=(a+2,0,0,A^-1 z); elapsed a+1 may be huge. Only the first
    min(a+1,N) observations and one possible late visit are inspected.
    """
    v = positive_word(state)
    work = Counter() if work is None else work
    n, duration = len(v), v[0] + 1
    work['phase_inverse_sweeps'] += 1
    work['local_gates'] += max(0, n - 2)
    source = (v[0] + 2, 0, 0) + inverse_sweep(v[1:])
    current, visits = source, 0
    for time in range(min(duration, n)):
        visits += current[-1] == 1
        if time + 1 < min(duration, n):
            current = ordinary(current, work)
    visits += int(duration > n + 1)
    local = Counter()
    image = exchange(v, local)
    work['local_gates'] += local.pop('gate_evaluations', 0)
    work.update(local)
    return dict(source=source, endpoint=(1, 1) + image, elapsed=duration,
                terminal_visits=visits, terminal_parity=visits % 2)

"""Conditional sweep after deleting one peak on the alternating even sector.

This is an exact reduction with a proved domain and local clock/parity.
Its direct counter still takes p_n-1 steps; no asymptotic speedup is claimed.
"""

from local_score_obstruction import sector
from mass_prefix import partial_sweep
from sixteen_section import is_catalan
from snaperz import sweep


def lift(state):
    """Unique retained sector lift; return None for a Catalan state outside D."""
    y = tuple(state)
    m = len(y)
    if m % 2 != 1 or not is_catalan(y):
        raise ValueError('an odd-width Catalan state is required')
    j = max(i for i, a in enumerate(y) if a)
    if j == 0:
        return (m, 1)+(0,)*(m-1)
    if j % 2 == y[0] % 2:
        x = y[:j]+(y[j]+1,)+(0,)*(m-j)
    else:
        x = y[:j+1]+(1,)+(0,)*(m-j-1)
    return x if sector(x) in (0, 1) else None


def step(state, *, validate=True, work=None):
    """Return (endpoint, elapsed physical sweeps, terminal-one visits).

With validation disabled, membership in D_m is a required promise.
The stopped sweep P is not the tail sweep used in other return families.
"""
    y = tuple(state)
    if validate and lift(y) is None:
        raise ValueError('state is outside the contracted sector domain')
    m = len(y)
    j = max(i for i, a in enumerate(y) if a)
    held = j % 2 == y[0] % 2
    output = partial_sweep(y) if held else sweep(y)
    before_root = (1,) if m == 1 else (1, m-1)+(0,)*(m-2)
    duration = 1+int(y == before_root)
    observable = int(y[0] % 2 == 1 and y[-1] == 1)
    if work is not None:
        work['contracted_steps'] += 1
        work['stopped_sweeps' if held else 'full_sweeps'] += 1
        work['gate_evaluations'] += j if held else m-1
        work['state_scan_cells'] += m
    return output, duration, observable


def count(width, max_steps=1000000):
    if type(width) is not int or width < 2 or width % 2:
        raise ValueError('positive even physical width at least two required')
    if type(max_steps) is not int or max_steps < 1:
        raise ValueError('positive integer step budget required')
    m = width-1
    root = current = (m,)+(0,)*(m-1)
    elapsed = visits = 0
    work = dict(contracted_steps=0, full_sweeps=0, stopped_sweeps=0,
                gate_evaluations=0, state_scan_cells=0)
    for _ in range(max_steps):
        current, duration, observable = step(current, validate=False, work=work)
        elapsed += duration
        visits += observable
        if current == root:
            assert elapsed == work['contracted_steps']+1
            return {'status': 'exact', 'width': width, 'period': elapsed,
                    'terminal_visits': visits, 'epsilon': visits % 2,
                    'pulses': (1+visits % 2)*elapsed-width+1, 'work': work}
    return {'status': 'step_budget', 'width': width, 'elapsed_so_far': elapsed,
            'visits_so_far': visits, 'endpoint': current, 'work': work}

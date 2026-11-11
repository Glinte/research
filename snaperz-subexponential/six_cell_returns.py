"""Exact six-cell entrances and first returns to a one-parameter section.

This module compresses a whole passage, including its clock and integer
terminal-one count. It does not yet count or iterate the section orbit.
"""

from collections import Counter
from math import lcm

from five_cell_dynamics import FiveCellOrbit
from four_cell_dynamics import checked_word, inject, section_prefix, section_return


def checked_tail(values):
    z = checked_word(values)
    if len(z) != 5:
        raise ValueError('five tail coordinates required')
    return z


def in_section(z):
    return sum(a <= 5 for a in z) >= 3


def in_corridor(z):
    return z[0] == 1 and z[1] >= 10 and z[2] == 3 and z[3] >= 8 and z[4] >= 6


def smaller_piece(z):
    return 'zero' if z[0] == 0 else 'pair' if z[:2] == (1, 0) else None


def corridor_exit(tail, work=None):
    z = checked_tail(tail)
    if not in_corridor(z):
        raise ValueError('arithmetic corridor input required')
    work = Counter() if work is None else work
    _, a, _, b, c = z
    repeats, residue = divmod(a - 6, 4)
    final_head = residue + 6
    mass = sum(z) + 1
    work['corridor_jumps'] += 1
    work['omitted_section_returns'] += 6 * repeats + 2
    return dict(kind='section', tail=(1, b + 4 * repeats + 2, 1, c + 4, final_head - 4),
                elapsed=repeats * (mass + 10) + final_head + 3,
                terminal_visits=4 * repeats + 1, head_one_returns=6 * repeats + 2)


def _step(z, work):
    duration = z[0] + 1
    visits = section_prefix(z, duration, work)
    target, clock = section_return(z, work)
    if clock != duration:
        raise AssertionError('inconsistent section clock')
    return target, clock, visits


def enter_section(tail, work=None, *, positive=False):
    """Classify an entrance, or compute a positive first return from the section.

    Smaller invariant pieces are reported explicitly. A short cycle
    missing the section returns its primitive ordinary period and count.
    Every other input reaches the section in <=12 explicit T steps plus
    at most one arithmetic corridor jump (<=13 steps in positive mode).
    """
    z = checked_tail(tail)
    work = Counter() if work is None else work
    small = smaller_piece(z)
    if positive and (not in_section(z) or small is not None):
        raise ValueError('section input outside the two smaller pieces required')
    if small is not None:
        return dict(kind=small, tail=z, elapsed=0, terminal_visits=0, head_one_returns=0)
    initial, clock, visits, returns = z, 0, 0, 0
    if positive:
        z, clock, visits = _step(z, work)
        returns = 1
    for explicit in range(13):
        if in_section(z):
            return dict(kind='section', tail=z, elapsed=clock,
                        terminal_visits=visits, head_one_returns=returns)
        if in_corridor(z):
            result = corridor_exit(z, work)
            result['elapsed'] += clock
            result['terminal_visits'] += visits
            result['head_one_returns'] += returns
            return result
        if explicit and z == initial:
            return dict(kind='short', tail=z, elapsed=clock,
                        terminal_visits=visits, head_one_returns=returns)
        if explicit < 12:
            z, duration, count = _step(z, work)
            clock += duration
            visits += count
            returns += 1
    raise AssertionError('six-cell entrance classification failed')


def first_return(tail, work=None):
    return enter_section(tail, work, positive=True)


def count_orbit(state, work=None, *, max_returns=100000):
    """Exact period and terminal visits, using O(M) section returns at mass M.

    The explicit cap prevents accidental replay of a huge binary-mass
    section orbit. A cap failure raises; it never returns a partial period.
    This is not yet the proposed polynomial-in-log(M) interval counter.
    """
    x = checked_word(state)
    if len(x) != 6 or type(max_returns) is not int or max_returns < 1:
        raise ValueError('six coordinates and a positive return cap required')
    work = Counter() if work is None else work
    if x[0] == 0:
        orbit = FiveCellOrbit(x[1:], work)
        return dict(period=orbit.period,
                    terminal_visits=orbit.terminal_visits(orbit.phase, orbit.period),
                    section_returns=0, mode='leading_zero')
    z = inject(x[1:], x[0] - 1, work)
    entrance = enter_section(z, work)
    kind, target = entrance['kind'], entrance['tail']
    if kind in ('zero', 'pair'):
        orbit = FiveCellOrbit(target[1:] if kind == 'zero' else target[2:], work)
        period = orbit.period if kind == 'zero' else lcm(2, orbit.period)
        return dict(period=period,
                    terminal_visits=orbit.terminal_visits(orbit.phase, period),
                    section_returns=0, mode=kind)
    if kind == 'short':
        return dict(period=entrance['elapsed'], terminal_visits=entrance['terminal_visits'],
                    section_returns=0, mode='short')
    start, clock, visits = target, 0, 0
    for returns in range(1, max_returns + 1):
        step = first_return(target, work)
        target = step['tail']
        clock += step['elapsed']
        visits += step['terminal_visits']
        work['arithmetic_section_returns'] += 1
        if target == start:
            return dict(period=clock, terminal_visits=visits,
                        section_returns=returns, mode='section')
    raise RuntimeError('arithmetic-section return cap exceeded; period not computed')

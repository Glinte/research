"""Projected root components by closed sweeps of the visible cells.

Only the next threshold return is needed. A label v represents one
section visit at each available surplus s >= slack(v).
"""

from dataclasses import dataclass
from typing import NamedTuple

from peak_gap_code import decode
from peak_gap_terminal import literal, slack
from terminal_recursion import marker_direct


def section(v, s):
    """The visible row just after the pull at the final visible gate."""
    if type(s) is not int or s < 0 or slack(v) > s:
        raise ValueError("insufficient surplus")
    return v + (2 + s - slack(v), 0)


class Arc(NamedTuple):
    end: tuple
    zeros: int
    positive: int

    @property
    def ticks(self):
        return self.zeros + self.positive


def arc(v, s):
    """One closed section step at surplus s on a covered input v."""
    if type(s) is not int or s < 0 or slack(v) > s:
        raise ValueError("insufficient surplus")
    w, zeros = literal(v, s, 2)
    u, positive = marker_direct(w, s)
    return Arc(u, zeros, positive)


@dataclass
class Component:
    labels: set
    rows: tuple
    positive: tuple

    def completions(self):
        """Number of full Catalan rows in the unrestricted projection bound."""
        from math import comb

        d = len(self.rows)-1
        return sum(count * ((s+1)*comb(2*d-s, d)//(d+1))
                   for s, count in enumerate(self.rows))


def component(m, d, step=arc):
    """Root component with m visible and d hidden cells.

    For d=0 this takes one packed lap on m cells. With d>=2 the answer
    is the entire projected component, including any extra cycles.
    The same closure formula need not hold for d=1.
    """
    if any(type(x) is not int for x in (m, d)) or m < 2 or d < 0 or d == 1:
        raise ValueError("use at least two visible cells and zero or >=2 hidden")
    origin = decode((1,)*(m-2))
    labels = {origin}
    stack = [origin]
    rows = [0]*(d+1)
    positive = [0]*(d+1)
    while stack:
        v = stack.pop()
        for s in range(slack(v), d+1):
            a = step(v, s)
            rows[s] += a.ticks
            positive[s] += a.positive
            if a.end not in labels:
                labels.add(a.end)
                stack.append(a.end)
    return Component(labels, tuple(rows), tuple(positive))


def new_laps(m, before, after, step=arc):
    """Return one section label, period and terminal visits per new m-lap."""
    older = component(m, before, step)
    newer = component(m, after, step)
    remaining = {v for v in newer.labels - older.labels if not slack(v)}
    result = []
    for v in sorted(remaining):
        if v not in remaining:
            continue
        ticks = visits = 0
        w = v
        while w in remaining:
            remaining.remove(w)
            a = step(w, 0)
            ticks += a.ticks
            visits += a.positive
            w = a.end
        assert w == v
        result.append((v, ticks, visits))
    return result

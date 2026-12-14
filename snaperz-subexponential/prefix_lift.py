"""Recover a single physical lap from weighted projected section arcs."""

from typing import NamedTuple

from peak_gap_code import decode
from peak_gap_terminal import slack
from prefix_thresholds import arc, section
from snaperz import sweep


class Lift(NamedTuple):
    label: tuple
    surplus: int
    tail: tuple

    def row(self):
        return section(self.label, self.surplus)+self.tail


class Passage(NamedTuple):
    end: Lift
    ticks: int
    visits: int


def start(n, d=2):
    """The section n-d-2 ticks before the packed root."""
    if type(n) is not int or type(d) is not int or not 0 <= d <= n-2:
        raise ValueError("need a nonnegative hidden length and two visible cells")
    return Lift(decode((1,)*(n-d-2)), d, (0,)*d)


def tail_power(x, ticks):
    """Small closed tail after ticks, counting terminals on outputs."""
    if not x or not ticks:
        return x, 0
    y = x
    visits = 0
    for i in range(1, ticks+1):
        y = sweep(y)
        visits += y[-1]
        if y == x:
            copies, rem = divmod(ticks, i)
            visits *= copies
            for _ in range(rem):
                y = sweep(y)
                visits += y[-1]
            break
    return y, visits


def advance(source, edge):
    """Apply one supplied projected arc. The source must be a physical lift."""
    _, s, z = source
    v, zeros, positive = edge
    delta = slack(v)
    pushes = s-delta
    if not (zeros > 0 and 0 <= pushes < positive):
        raise ValueError("inconsistent section clocks")

    # Count the source and all outputs except the final one.
    visits = z[-1] if z else 0
    z, count = tail_power(z, zeros-1)
    visits += count
    t = (1,)+z
    for _ in range(pushes):
        t = sweep(t)
        visits += t[-1]
        t = (t[0]+1,)+t[1:]
    t, count = tail_power(t, positive-pushes)
    visits += count
    end = Lift(v, delta+t[0]-1, sweep(t[1:]))
    return Passage(end, zeros+positive, visits)


def count(n, d=2, step=arc):
    """Use only the projected arcs encountered by the packed lap."""
    origin = start(n, d)
    state = origin
    period = visits = 0
    while True:
        passage = advance(state, step(state.label, state.surplus))
        period += passage.ticks
        visits += passage.visits
        state = passage.end
        if state == origin:
            epsilon = visits % 2
            return dict(period=period, epsilon=epsilon,
                        pulses=(1+epsilon)*period-n+1)

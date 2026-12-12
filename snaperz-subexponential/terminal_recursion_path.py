"""Contract all the common marker steps between the two threshold returns."""

from dataclasses import dataclass

from peak_gap_terminal import Count, Thresholds, reverse, slack
from terminal_recursion import marker


@dataclass(frozen=True)
class Edge:
    vertex: tuple
    color: int
    duration: int
    visits: int
    expanded: int


def boundary(v, s, table):
    """First return of Q_(j,s+1) to excess <=s with its full weight."""
    t = 0
    while True:
        v, a = table.hit(v, s+1, 2)
        v, b = table.hit(v, s+1, 1)
        t += a+b
        if slack(v) <= s:
            return v, t


def internal(v, s, color, table):
    """F_color at L_s(v), with the L_s removed from both ends."""
    if color == 1:
        w, t = table.hit(reverse(v, s), s, 2)
        return Edge(w, color, 1+t, 1+t, 1)
    if color == 2:
        if hasattr(table, "bound"):
            w, t = table.bound(v, s)
        else:
            w, t = boundary(reverse(v, s), s, table)
        return Edge(w, color, 1+t, 0, 1)
    raise ValueError("color must be 1 or 2")


def chain(v, s, color, table):
    """Cross copies and contract the coincident internal edges along the way."""
    w, length = marker(v, s, table)
    return Edge(reverse(w, s), 3-color if length % 2 else color, length-1,
                (length-1 + (color == 2))//2, length-1)


def path(n, table=None):
    """Edges along the canonical path, starting and ending with a loop."""
    if type(n) is not int or n < 3:
        raise ValueError("width at least three required")
    if table is None:
        table = Thresholds()
    v = (1,)*(n-3)
    c = 2
    yield Edge(v, c, 2*n-3, 0, 1)
    method = chain
    while True:
        edge = method(v, 0, c, table)
        yield edge
        if (edge.vertex, edge.color) == (v, c):
            return
        v, c = edge.vertex, edge.color
        method = internal if method is chain else chain


def count(n, table=None):
    """Packed period and terminal statistics from the contracted path."""
    if type(n) is not int or n < 2:
        raise ValueError("width at least two required")
    if n == 2:
        return Count(2, 1, 1, 1, 1)
    period = visits = runs = 0
    for i, edge in enumerate(path(n, table)):
        period += (1 if i == 0 else 2)*edge.duration
        visits += (1 if i == 0 else 2)*edge.visits
        runs += (1 if i == 0 else 2)*edge.expanded
    period -= edge.duration
    visits -= edge.visits
    runs -= edge.expanded
    color, weight = edge.color, edge.duration
    if i % 2:
        if ((weight+1)//2) % 2:
            color = 3-color
        weight = 1
    return Count(period, visits, runs//2, color, weight)

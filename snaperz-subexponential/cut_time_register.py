"""Contract all the column contacts to a single moving integer."""

from dataclasses import dataclass

from cut_time_ports import PortTable
from cut_time_threshold import (
    advance, crossing, crossing_center, inverse_sweep, motion_center,
    pile, position, reflect, retreat, sweep,
)


def section(u):
    """X(u) at the middle of the four-particle extension."""
    b = position(u)
    return u[:b]+(u[b]+2, 1, 1)+(0,)*(len(u)-b+1)


def base(u):
    """Write u=A^l x for a unique post-U x followed by l >= 0 rises."""
    while u[position(u)] == 1:
        u = inverse_sweep(u)
    return u


def scatter(level, peak, half):
    """One lower arch. -1 exits, None denotes the extra port O."""
    if level is not None:
        if level < peak:
            return -1
        if level >= peak+2:
            return level
    i = 0 if level is None else level-peak+1
    j = (half-2-i) % 3
    return peak+j-1 if j else None


def height_state(x, r):
    """Recover the local row at an exit below the crest."""
    u = x
    for _ in range(r-position(x)+1):
        u = sweep(u)
    return u


@dataclass(frozen=True)
class Match:
    other: tuple
    weight: int
    visits: int
    center: tuple | None


class RegisterTable(PortTable):
    """With a width-k input row, find the partner in width k+4."""

    def __init__(self):
        super().__init__()
        self.crossed = 0

    def first_return(self, u):
        """Next X(v) from X(u), actual time and terminal visits."""
        edge = self.match(reflect(u))
        repeat = 1 + (edge.center is not None)
        return edge.other, repeat*edge.weight, repeat*edge.visits//2

    def match(self, u):
        """Involution taking u to the first X(v) label after X(K u)."""
        x = base(u)
        level = position(u)-1 if x != u else None
        weight = position(u)-position(x)+1
        visits = 0
        # The pending arc charge allows a fixed Q midpoint to be
        # constructed without opening the whole arc.
        pending = weight-1
        while True:
            v = crossing(x)
            if level is not None and x == v:
                center = motion_center(crossing_center(x), level+1, pending)
                return Match(u, weight, visits, center)
            h, s = advance(v)
            if level is not None and level < h:
                return Match(height_state(v, level), weight+level-position(v)+2,
                             visits, None)

            self.crossed += 1
            arc = self.arc(s)
            z = retreat(arc.other)
            cost = 2+2*h-position(v)-position(z)+2*arc.half
            if level is not None and level >= h+2:
                if v == z:
                    w = motion_center(arc.center, h, arc.half)
                    center = motion_center(w, level+1, pending+cost//2)
                    hits = cost//2 if level == len(u) else 0
                    return Match(u, weight+cost//2, visits+hits, center)
                pending += cost
                weight += cost
                if level == len(u):
                    visits += cost
            else:
                i = 0 if level is None else level-h+1
                next_level = scatter(level, h, arc.half)
                j = 0 if next_level is None else next_level-h+1
                fixed = i == j and v == z
                if h == len(u)-1:
                    a = (arc.half+1-i)//3
                    hits = 2*a
                    if i == 2:
                        hits += h-position(v)+2
                    if j == 2:
                        hits += h-position(z)+2
                    visits += hits//2 if fixed else hits
                if fixed:
                    center = self.transfer(v, i).center
                    return Match(u, weight+cost//2, visits, center)
                weight += cost
                if j == 0:
                    return Match(crossing(z), weight+1, visits, None)
                level = h+j-1
                pending = level-position(z)+1
            x = z

    def count(self, n):
        if type(n) is not int or n < 6 or n % 2:
            raise ValueError("need an even width at least six")
        x = (n-4,)+(0,)*(n-5)
        weight = visits = contacts = 0
        while True:
            edge = self.match(x)
            weight += edge.weight
            visits += edge.visits
            contacts += 1
            if edge.center is not None:
                center = edge.center
                break
            x = reflect(edge.other)
            if x == edge.other:
                center = crossing_center(pile(x, position(x)))
                break
        return {"period": 2*weight, "visits": visits, "epsilon": visits % 2,
                "pulses": 2*weight*(1+visits % 2)-n+1, "center": center,
                "contacts": contacts}

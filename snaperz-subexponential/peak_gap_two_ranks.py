"""Eliminate two ranks via a parity-sensitive level restriction."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from peak_gap_graph import Walk, crossing, forward, motion_center, pile, reflect
from peak_gap_passage import lift
from peak_gap_ports import PortGraph, fixed_center
from peak_gap_release import gap, last
from snaperz import sweep


@dataclass(frozen=True)
class Endpoint:
    """One external end of a level walk, with the charge at that end."""

    row: tuple
    weight: int
    terminal: int


def base(x):
    """Vertex at the start of the current D run."""
    while gap(x) == 1:
        x = inverse_sweep(x)
    return x


class TwoRanks(PortGraph):
    def __init__(self):
        super().__init__()
        self.levels = 0
        self.links = 0
        self.bypassed = 0

    def threshold(self, start, r):
        """Start J, pass through H=r only on an even arc.

        A fixed match returns its centre already lifted by the final particle.
        """
        x = start
        weight = visits = 0
        while True:
            part = self.walk(x, r)
            weight += part.weight
            visits += part.visits
            if part.center is not None:
                ell = 2*(r-last(x))+2+part.weight
                center = motion_center(part.center, r+1, ell)
                return Walk(start, weight, visits, center)
            y = part.other
            h = forward(y)[0]
            if h > r:
                return Walk(y, weight, visits, None)
            assert h == r
            arc = self.motion(y)
            if arc.ticks % 2:
                return Walk(y, weight, visits, None)
            self.bypassed += 1
            x = arc.other
            factor = 1 if x == y else 2
            weight += factor*(1+arc.ticks+2*r-last(x)-last(y))
            if r == len(x)-1:
                visits += factor*arc.ticks
            if x == y:
                center = fixed_center(arc.center, r, arc.ticks//2-1)
                return Walk(start, weight, visits, center)

    def end(self, x, r):
        """Encode a level stop as one Catalan row at width len(x)."""
        h = forward(x)[0]
        delta = r-last(x)
        if last(x) <= r < h:
            row = x
            for _ in range(delta+1):
                row = sweep(row)
            return Endpoint(row, 2*delta+3, 2*delta+2)
        assert h == r
        arc = self.motion(x)
        assert arc.ticks % 2
        z = arc.other
        return Endpoint(crossing(z), 2*delta+3+2*(r-last(z)+arc.ticks),
                        2*delta+2+arc.ticks-1)

    def level(self, x, r):
        """One link from the level and the parity-adjusted stopping set."""
        self.levels += 1
        path = self.threshold(x, r)
        a = self.end(x, r)
        other = path.other
        ticks = a.weight + path.weight
        assert path.visits % 2 == 0
        visits = a.terminal + path.weight - path.visits//2
        out = a.row
        if path.center is None:
            b = self.end(other, r)
            ticks += b.weight
            visits += b.terminal
            out = b.row
        return Walk(out, ticks, visits if r == len(x)-1 else 0, path.center)

    def link(self, u):
        """The matching opposite K on arbitrary lower Catalan rows."""
        self.links += 1
        if gap(u) == 1:
            return self.level(base(u), last(u)-1)
        x = crossing(u)
        arc = self.motion(x)
        h = forward(x)[0]
        z = arc.other
        if arc.ticks % 2:
            return self.level(z, h)
        half = h-last(x)+h-last(z)+arc.ticks+2
        hits = arc.ticks//2 if h == len(x)-1 else 0
        if x == z:
            center = fixed_center(arc.center, h, arc.ticks//2)
            return Walk(u, half, hits, center)
        return Walk(crossing(z), 2*half, 2*hits, None)

    def count(self, width):
        """Count by a path on Catalan rows two widths smaller."""
        if type(width) is not int or width < 3:
            return super().count(width)
        u = (width-2,) + (0,)*(width-3)
        ticks = visits = 0
        while True:
            result = self.link(u)
            ticks += result.weight
            visits += result.visits
            if result.center is not None:
                center = result.center
                break
            u = reflect(result.other)
            if u == result.other:
                center = inverse_sweep(lift(pile(u, last(u))))
                break
        epsilon = visits % 2
        return dict(period=ticks, epsilon=epsilon, visits=visits, center=center,
                    pulses=ticks*(1+epsilon)-width+1)

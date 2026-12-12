"""Contract isolated ordinary arches to three ports in the native graph."""

from dataclasses import dataclass

from cut_time_threshold import (
    ThresholdTable, advance, column, crossing, crossing_center, decode,
    inverse_sweep, motion_center, pile, position, retreat, sweep,
)


@dataclass(frozen=True)
class Transfer:
    other: tuple
    port: int
    count: int
    weight: int
    visits: int
    center: tuple | None


class PortTable(ThresholdTable):
    """Use residue modulo three on every fully subthreshold arch."""

    def __init__(self):
        super().__init__()
        self.transfers = 0
        self.skipped = 0

    def transfer(self, x, i):
        """Pass from port i at x to the other port of this same arch."""
        peak, s = advance(x)
        arc = self.arc(s)
        z = retreat(arc.other)
        j = (arc.half-2-i) % 3
        a = (arc.half+1-i)//3
        fixed = x == z and i == j
        count = a if fixed else 2*a
        weight = 3*count
        if a and not i:
            weight += 1+peak-position(x)
        if a and not j and not fixed:
            weight += 1+peak-position(z)
        hits = count if peak == len(x)-1 else 0
        center = None
        if fixed:
            if arc.half % 2:
                center = crossing_center(pile(arc.center, peak+1))
            else:
                y = pile(inverse_sweep(arc.center), peak+1)
                center = motion_center(y, peak+2, 1)
        return Transfer(z, j, count, weight, hits, center)

    def skip(self, x, via_motion, wall):
        """Skip a nonempty string of isolated rows below the wall."""
        if via_motion:
            # At O, ready for Q after changing coordinates by sigma.
            z = decode(x)
            if z is None or position(z) != position(x):
                return None
            core, i = crossing(z), 0
            peak, s = advance(core)
        else:
            # At either of the two highest column entries, ready for P.
            level, y = advance(x)
            core = decode(y)
            if core is None:
                return None
            peak, s = advance(core)
            i = level-peak
            if i < 1:
                return None
        if wall is not None and peak+2 >= wall:
            return None

        # A nonempty string requires L >= i+2. Avoid the recursive
        # lower call otherwise by checking at most five ordinary steps.
        for _ in range(2*i+1):
            s = sweep(s)
            if position(s) == peak:
                return None
        t = self.transfer(core, i)
        self.transfers += 1
        self.skipped += t.count
        if t.center is not None:
            return x, False, t
        if t.port == 0:
            v = crossing(t.other)
            return column(v, position(v)), False, t
        return retreat(column(t.other, peak+t.port-1)), True, t

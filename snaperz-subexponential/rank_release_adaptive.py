"""Jump across the longest free interval available at any high rank."""

from typing import NamedTuple

from arithmetic_return_family import inverse_sweep
from local_score_obstruction import sector
from mass_prefix import project
from peak_gap_passage import Table, lift
from peak_gap_release import gap, last
from snaperz import sweep


class Jump(NamedTuple):
    row: tuple
    ticks: int
    visits: int
    cut: int | None


class Adaptive(Table):
    """Forward passage table with a choice of cut at every jump."""

    def _rise(self, y, target):
        """Hit target starting at it, from a lift, or from an immediate move."""
        r = last(y)
        t = 0
        if r == target or gap(y) != 1:
            z = sweep(y)
            if last(z) > r:
                t, y = 1, z
            else:
                assert r == target or last(z) < r
                t, y = self.arc(y)
        if last(y) >= target:
            return t, y
        # A first rise or a returning D ends with a singleton one site ahead.
        r = last(y)
        s = 1
        if r >= 2 and y[r-2] and y[r-1] == 1:
            if sector(project(y, len(y)-2)) is not None:
                s = 2
        v = project(y, len(y)-s)
        assert y == lift(v, s)
        for _ in range(target-r):
            d, v = self.passage(v, s)
            t += d
        return t, lift(v, s)

    def _contact(self, y, target):
        """First positive hit of at least target, known to occur on a packed lap."""
        pending = []
        while last(y) < target and gap(y) >= 2:
            # Drop a singleton that cannot move until the next lower hit.
            r = last(y)
            pending.append((r, target))
            y, target = project(y, len(y)-1), r-1
        t, w = self._rise(y, target)
        while pending:
            r, target = pending.pop()
            # One step before that hit the dropped particle still sits at r.
            u = inverse_sweep(w)
            y = u[:r] + (1,) + (0,)*(len(u)-r)
            d, w = self._rise(y, target)
            t += d-1
        return t, w

    def jump(self, x, minimum=1):
        """Advance a packed phase through the last first contact, inclusive."""
        after = sweep(x)
        best = None
        m = 0
        previous = -1
        for q, pile in enumerate(after):
            if not pile:
                continue
            if m >= minimum and q > previous+1:
                t, v = self._contact(project(x, m), q-1)
                assert t >= 2 and last(v) == q-1
                if best is None or t >= best[0]:
                    best = t, m, q, v
            m += pile
            previous = q
        if best is None:
            return Jump(after, 1, x[-1], None)
        t, cut, q, v = best
        z, visits = self.power(x[q:], t-1)
        before = inverse_sweep(v)[:q] + z
        return Jump(sweep(before), t, visits+z[-1], cut)

    def packed(self, width, minimum=1):
        """Count a primitive packed lap, allowing cuts m >= minimum."""
        if type(width) is not int or width < 1:
            raise ValueError("positive width required")
        if type(minimum) is not int or not 1 <= minimum <= width:
            raise ValueError("minimum must be a rank in the row")
        x = (width,) + (0,)*(width-1)
        ticks = visits = jumps = 0
        while True:
            x, d, h, _ = self.jump(x, minimum)
            ticks += d
            visits += h
            jumps += 1
            if x[0] == width:
                bit = visits % 2 if width > 1 else 0
                return dict(period=ticks, visits=visits, epsilon=bit,
                            pulses=(1+bit)*ticks-width+1, jumps=jumps)

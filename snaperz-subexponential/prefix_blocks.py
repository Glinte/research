"""One liftable 32-level descent at every wall b+32, b=160,192,..."""

from typing import NamedTuple

from arithmetic_return_family import inverse_sweep
from prefix_descent import ballot
from snaperz import sweep
from wall_stacks import Stacks


FIRST = 160
BLOCK = 32
HORIZON = 7892
DESCENT = (
    "Q10Q3QD3QD2Q3QDDDD2QDDQ1Q3Q2Q01Q3QDD0103030303Q01QDDQ3QD03QD"
    "0103QD233QD13QD10QD12QDD0QD012QD1QDDQ2QDDDQDDD1QDD"
)
RETURN = "3Q"*8


def deletions(width):
    """Erasure times of the all-ones word within the certificate horizon."""
    row = (1,)*width
    events = set()
    for t in range(1, HORIZON+1):
        row = sweep(row)
        if row and row[-1]:
            events.add(t)
            row = row[:-1]
    return frozenset(events)


class Phase(NamedTuple):
    # Store e_i. Positive sign denotes i, negative sign denotes Qi.
    sign: int
    tick: int
    suffix: tuple


class BlockStacks(Stacks):
    """Mass arguments omit b. Addresses start with one signed b-wall phase."""

    def __init__(self):
        super().__init__()
        self.events = deletions(FIRST)
        if self.events != deletions(FIRST+BLOCK):
            raise ValueError("the erasure records do not agree")
        self.root = (Phase(-1, min(self.events)-1, ()),)
        self.peak = 0

    def _step(self, sign, t, z):
        """One sweep of G^t O_b || z, retaining only the suffix."""
        if sign == 1:
            if t >= HORIZON:
                raise ValueError("end of common erasure record")
            self.peak = max(self.peak, t+1)
            return t+1, sweep((1,)*(t+1 in self.events)+z)
        if t <= 0:
            raise ValueError("beginning of common erasure record")
        y = inverse_sweep(z)
        if t in self.events:
            if not y or y[0] != 1:
                raise ValueError("missing singleton before an inverse arrival")
            y = y[1:]
        return t-1, y

    def _turn(self, x):
        if len(x) > 1:
            return super()._turn(x)
        (sign, t, z), = x
        return (Phase(-sign, t, z),)

    def _birth(self, x):
        if len(x) > 1:
            return super()._birth(x)
        (_, t, z), = x
        if len(z) != sum(u <= t for u in self.events):
            raise ValueError("suffix has the wrong width")
        mass = sum(z)-len(z)+1
        row = z+(1,)
        if mass < 1 or self._step(1, t, row)[1][-1]:
            raise ValueError("expected the last positive phase at minimum mass")

        # Entry is the first row with positive preceding site in reverse.
        # When z is empty the preceding site only starts positive at t=0.
        duration = 0
        while not (row[-2] if len(row) > 1 else t == 0):
            t, row = self._step(-1, t, row)
            if row[-1] != 1:
                raise ValueError("a minimum-mass run lost its singleton")
            duration += 1
        return mass, duration

    def _outside(self, mass, x):
        if len(x) > 1:
            return super()._outside(mass, x)
        (sign, t, z), = x
        birth, duration = self.birth(x)
        if mass < birth:
            raise ValueError("missing phase at this mass")
        row = z+(1+mass-birth,)
        if sign == 1:
            # From e_i find the next entry, then its last positive row.
            start = t
            t, row = self._step(1, t, row)
            if row[-1]:
                raise ValueError("expected a clearing")
            while not row[-1]:
                t, row = self._step(1, t, row)
            distance = t-start
            while True:
                u, y = self._step(1, t, row)
                if not y[-1]:
                    break
                t, row = u, y
        else:
            # From e_j run back to its entry, then to the preceding e_i.
            for _ in range(mass-birth+duration):
                t, row = self._step(-1, t, row)
                if not row[-1]:
                    raise ValueError("incomplete positive run")
            start = t
            t, row = self._step(-1, t, row)
            if row[-1]:
                raise ValueError("expected the last zero")
            while not row[-1]:
                t, row = self._step(-1, t, row)
            distance = start-t
        return (Phase(-sign, t, row[:-1]),), distance


class Certificate(NamedTuple):
    ticks_used: int
    peak_surplus: int
    terminal_duration: int
    extra_to_return: int


def verify(table=None, descent=DESCENT, back=RETURN):
    """Verify all positive endpoints and the mass allocation across the block."""
    w = table if table is not None else BlockStacks()
    x = w.root + (0,)*BLOCK
    peak = extra = 0
    for index, part in enumerate((descent, back)):
        for c in part:
            i = len(x)-1
            birth = r = w.birth(x)[0]
            if c == 'Q':
                x = w.turn(x)
            elif c == 'D':
                if not i or x[-1] <= 0:
                    raise ValueError("cannot remove this digit")
                x = x[:-1]
            elif c in '0123456789':
                r += int(c)
                y, _ = w.outside(r, x)
                if min(w.zeros(r, x), w.zeros(r, y)) <= 0:
                    raise ValueError("a reflection has a zero endpoint")
                x = y
            else:
                raise ValueError("unknown step")
            peak = max(peak, r-1-i)
            extra = max(extra, r-1-3*i)
            # The tighter allocation in prefix-allowance.md leaves two
            # units over the birth mass and one over the matching mass.
            # The return is used only if a full block still follows it.
            j = i + index*BLOCK
            budget = 1+j+2+(j+1)//2
            if birth+2 > budget or r+1 > budget:
                raise ValueError("outside the alternating mass allocation")
        if not index:
            if extra or len(x) != 1:
                raise ValueError("descent did not fit the bottom allocation")
            birth, duration = w.birth(x)
            if birth != 1 or duration <= 0:
                raise ValueError("need a minimum-mass address with positive duration")
    if x != w.root:
        raise ValueError("return path did not reach the packed address")
    if extra > 2*BLOCK:
        raise ValueError("cannot concatenate the blocks")
    return Certificate(w.peak, peak, duration, extra)


def labels(h, d):
    """Guaranteed number of projected labels via complete blocks and truncation."""
    if type(h) is not int or type(d) is not int or h < 1 or d < 2:
        raise ValueError("need a positive wall height and at least two hidden cells")
    available = d-3*((-h) % BLOCK)
    lowest = max(FIRST, h-available//2)
    cut = lowest+(-lowest) % BLOCK
    return ballot(available+2, h-cut) if cut < h else 1


if __name__ == "__main__":
    print(verify())

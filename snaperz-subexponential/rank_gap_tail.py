"""Critical component-list weights on a finite isolated rank trajectory."""

from fractions import Fraction
from typing import NamedTuple

from carry_return_activation import piles
from local_score_obstruction import sector
from rank_cover import contacts, step


class Block(NamedTuple):
    row: tuple
    missed: int
    extra: int  # zero for the final component

    def weight(self, paired):
        r = len(self.row)
        if paired:
            assert r % 2 == 0
            return Fraction(4, 27)**(r//2)*Fraction(3, 2)**self.missed
        return Fraction(1, 4)**r * 2**self.missed


def blocks(start, horizon):
    n = len(start)
    row = start
    peak = list(row)
    seen = contacts(row)
    for _ in range(horizon):
        row = step(row)
        seen |= contacts(row)
        peak = list(map(max, peak, row))
    a = 0
    for b in range(1, n+1):
        if seen >> b & 1:
            continue
        x = tuple(p-start[a] for p in start[a:b])
        d = len(x)-1-(peak[b-1]-start[a])
        e = start[b]-peak[b-1]-2 if b < n else 0
        assert min(d, e) >= 0
        yield Block(x, d, e)
        a = b


def probability(parts, paired=False):
    """Probability of the indicated cylinder, omitting the final gap."""
    base = Fraction(3, 2) if paired else 2
    weight = Fraction(1)
    site = 0
    if paired:
        phase = sector(piles(parts[0].row))
        assert phase is not None
    for i, block in enumerate(parts):
        if paired:
            assert sector(piles(block.row)) == (phase-site) % 2
        weight *= block.weight(paired)
        if i+1 < len(parts):
            weight /= base**(block.extra+1)
            site += len(block.row)+1-block.missed+block.extra
    slack = sum(v.missed for v in parts)-sum(1+v.extra for v in parts[:-1])
    return weight, slack

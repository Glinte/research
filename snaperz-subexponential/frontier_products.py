"""Large least common multiples from arithmetic progressions of silent periods."""

from dataclasses import dataclass
from math import gcd

from frontier_balanced import Balanced, quadratic
from frontier_box_jump import Observation


def progression(scale):
    """Emit each period in a full step-54 progression, with its source block."""
    if type(scale) is not int or scale < 1:
        raise ValueError("positive integer scale required")
    previous = None
    for j in reversed(range(scale//100+1)):
        q = 58*scale+1-9*j
        load = 4*scale+1-18*j
        offset = 13*j-84*j*j
        first = 1 if previous is None else max(1, previous+1-offset)
        for b in range(first, (load+1)//2):
            a = load-2*b
            if previous is not None and b+offset != previous+1:
                raise AssertionError("gap in the period progression")
            previous = b+offset
            yield quadratic(q, a, b), Balanced(q, (a, b))


@dataclass(frozen=True)
class Product:
    blocks: tuple
    period: int

    @property
    def width(self):
        return sum(block.width for block in self.blocks)

    def state(self):
        return tuple(v for block in self.blocks for v in block.state())

    def at(self, time):
        first = self.blocks[0].at(time)
        rest = tuple(v for block in self.blocks[1:] for v in block.at(time).endpoint)
        return Observation(first.endpoint+rest, 0, first.head_one_returns)


def product_of(pairs):
    """Keep only blocks which strictly increase the running LCM."""
    blocks, period = [], 1
    for value, block in pairs:
        factor = value//gcd(value, period)
        if factor > 1:
            blocks.append(block)
            period *= factor
    if not blocks:
        raise ValueError("at least one nontrivial block required")
    return Product(tuple(blocks), period)


def long_silent(scale):
    return product_of(progression(scale))

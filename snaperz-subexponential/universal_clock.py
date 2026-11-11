"""Silent cap-five witnesses for every finite cyclic factor.

The constructor uses proved wave and packet periods, without an orbit.
Only materialize() expands the compact description to its physical width.
See universal-odometer.md for the universal bulk odometer consequence.
"""

from dataclasses import dataclass
from math import lcm

from bounded_four_wave import wave_period, wave_state
from bounded_three import shield_block
from wave_suffix_return import PacketState


@dataclass(frozen=True)
class SilentBlock:
    kind: str
    size: int

    def __post_init__(self):
        if type(self.size) is not int:
            raise ValueError('integer block size required')
        if not ((self.kind == 'wave' and self.size >= 5)
                or (self.kind == 'shield' and self.size == 4)
                or (self.kind == 'packet' and self.size >= 4)):
            raise ValueError('unknown block kind or invalid size')

    @property
    def width(self):
        return self.size + (2 if self.kind == 'packet' else 0)

    @property
    def period(self):
        if self.kind == 'wave':
            return wave_period(self.size)
        return 3 if self.kind == 'shield' else 6 * self.size - 9

    def materialize(self):
        if self.kind == 'wave':
            return wave_state(self.size)
        if self.kind == 'shield':
            return shield_block(self.size)
        return PacketState(self.size, 1, (1, 0)).materialize()


@dataclass(frozen=True)
class ClockWitness:
    modulus: int
    blocks: tuple

    def __post_init__(self):
        if type(self.modulus) is not int or self.modulus < 1:
            raise ValueError('positive integer modulus required')
        object.__setattr__(self, 'blocks', tuple(self.blocks))
        if any(not isinstance(block, SilentBlock) for block in self.blocks):
            raise ValueError('silent blocks required')
        if self.period % self.modulus:
            raise ValueError('block periods do not realize the requested modulus')

    @property
    def width(self):
        return sum(block.width for block in self.blocks)

    @property
    def period(self):
        return lcm(*(block.period for block in self.blocks))

    def materialize(self):
        out = []
        for block in self.blocks:
            out.extend(block.materialize())
        return tuple(out)


def modulus_witness(modulus):
    """Construct a period divisible by modulus, at width <= 4*modulus.

    Repeated division by three is the only factor extraction. The empty
    modulus-one witness has width zero and period one by convention.
    """
    if type(modulus) is not int or modulus < 1:
        raise ValueError('positive integer modulus required')
    reduced, power = modulus, 1
    while reduced % 3 == 0:
        reduced //= 3
        power *= 3
    blocks = []
    if reduced > 1:
        period = reduced if reduced % 3 == 1 else 2 * reduced
        if period == 4:
            period = 16
        blocks.append(SilentBlock('wave', (period + 8) // 3))
    if power == 3:
        blocks.append(SilentBlock('shield', 4))
    elif power > 3:
        blocks.append(SilentBlock('packet', (max(power, 27) + 9) // 6))
    return ClockWitness(modulus, tuple(blocks))


def embed_permutation(cycle_lengths):
    """Preserve the complete supplied order as a period divisor.

    Width is at most four times the permutation degree. This constructs
    one cyclic clock, not an action on all labelled permutation inputs.
    """
    lengths = tuple(cycle_lengths)
    blocks = []
    for length in lengths:
        blocks.extend(modulus_witness(length).blocks)
    return ClockWitness(lcm(*lengths), tuple(blocks))

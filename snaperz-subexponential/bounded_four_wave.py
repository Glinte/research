"""Explicit cap-four waves and independent products with large periods.

See bounded-four-waves.md. No orbit construction is used by these routines.
This is a supplied family, not a recognizer for all cap-four cycles.
"""

from dataclasses import dataclass
from math import lcm

from bounded_three import shield_block


def wave_period(width):
    if type(width) is not int or width < 5:
        raise ValueError('integer width >= 5 required')
    return 3*width-8


def wave_state(width, time=0):
    """A**time of (B_(width-1,0)+e_0)||0, in linear coordinate work."""
    period = wave_period(width)
    if type(time) is not int:
        raise ValueError('integer time required')
    t, k = time % period, width-1
    before = shield_block(k, t-1)
    if t <= k-3:
        after = shield_block(k, t)
        return before[:t+1]+after[t+1:]+(0,)
    state = list(before)
    position = k-1 if t == k-2 else (period-t)//2
    state[position] += 1
    return tuple(state)+(0,)


def recognize_roots(state):
    """Parse a concatenation of phase-zero waves, or return None.

    Invalid Catalan input is an error. This does not recognize arbitrary
    phases or the whole occupancy-four domain. Empty input is allowed.
    """
    state = tuple(state)
    height, cuts = 0, []
    for i, value in enumerate(state):
        if type(value) is not int or value < 0:
            raise ValueError('a Catalan state is required')
        height += value-1
        if height < 0:
            raise ValueError('a Catalan state is required')
        if height == 0:
            cuts.append(i+1)
    if height:
        raise ValueError('a Catalan state is required')
    widths, start = [], 0
    for end in cuts:
        width = end-start
        if width < 5 or state[start:end] != wave_state(width):
            return None
        widths.append(width)
        start = end
    return WaveProduct(tuple((width, 0) for width in widths))


@dataclass(frozen=True, slots=True)
class WaveProduct:
    blocks: tuple  # (width, phase), with boundaries explicitly supplied

    def __post_init__(self):
        normalized = []
        for width, phase in self.blocks:
            period = wave_period(width)
            if type(phase) is not int:
                raise ValueError('integer phases required')
            normalized.append((width, phase % period))
        object.__setattr__(self, 'blocks', tuple(normalized))

    @property
    def width(self):
        return sum(width for width, _ in self.blocks)

    @property
    def period(self):
        return lcm(*(wave_period(width) for width, _ in self.blocks))

    def state_at(self, time):
        if type(time) is not int:
            raise ValueError('integer time required')
        out = []
        for width, phase in self.blocks:
            out.extend(wave_state(width, phase+time))
        return tuple(out)

    def advance(self, duration):
        if type(duration) is not int or duration < 0:
            raise ValueError('nonnegative integer duration required')
        return dict(endpoint=self.state_at(duration), elapsed=duration,
                    terminal_visits=0, terminal_parity=0,
                    primitive_period=self.period, literal_sweeps=0)


def consecutive_family(blocks):
    """Explicit superpolynomial-period witnesses, with widths 5,...,blocks+4."""
    if type(blocks) is not int or blocks < 1:
        raise ValueError('positive integer block count required')
    return WaveProduct(tuple((width, 0) for width in range(5, blocks+5)))


def embed_permutation(cycle_lengths):
    """Map a supplied permutation cycle list to waves of total width <=4*degree.

    The resulting period is a multiple of the input order with its power
    of three removed. Only division by three is needed, not factorization.
    """
    lengths = tuple(cycle_lengths)
    blocks = []
    for length in lengths:
        if type(length) is not int or length < 1:
            raise ValueError('positive integer cycle lengths required')
        reduced = length
        while reduced % 3 == 0:
            reduced //= 3
        if reduced == 1:
            continue
        period = reduced if reduced % 3 == 1 else 2*reduced
        if period == 4:
            period = 16
        blocks.append(((period+8)//3, 0))
    return WaveProduct(tuple(blocks))

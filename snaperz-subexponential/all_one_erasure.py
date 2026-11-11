"""Capped unary certificates for G^t(1^n), valid at every input width n.

Construction is charged in t and in the discovered unary walk length.
This computes a fixed-time family, not the full erasure time or period.
"""

from dataclasses import asdict, dataclass

from binary_sweep_transducer import (
    TRANSITIONS, cascade_feed, decode_composition, is_dyck,
)


def natural(value, name):
    if type(value) is not int or value < 0:
        raise ValueError(f'{name} must be a nonnegative integer')


@dataclass(frozen=True)
class Work:
    letters: int
    layer_dispatches: int
    binary_transitions: int
    stored_configurations: int
    configuration_symbols: int


class LetterLimit(Exception):
    """The bounded discovery is incomplete, not a negative certificate."""

    def __init__(self, work):
        super().__init__('unary walk has not repeated within the input-letter cap')
        self.work = work


@dataclass(frozen=True)
class CompressedBits:
    prefix: str
    block: str
    copies: int
    suffix: str = ''

    @property
    def bit_length(self):
        return len(self.prefix) + self.copies * len(self.block) + len(self.suffix)

    @property
    def width(self):
        return (self.prefix.count('0') + self.copies * self.block.count('0')
                + self.suffix.count('0'))

    def trim_ones(self):
        suffix = self.suffix.rstrip('1')
        if suffix:
            return CompressedBits(self.prefix, self.block, self.copies, suffix)
        if self.copies and '0' in self.block:
            if self.block.endswith('0'):
                return CompressedBits(self.prefix, self.block, self.copies)
            return CompressedBits(self.prefix, self.block, self.copies - 1,
                                  self.block.rstrip('1'))
        return CompressedBits(self.prefix.rstrip('1'), '', 0)

    def materialize(self, max_bits=10000):
        natural(max_bits, 'max_bits')
        if self.bit_length > max_bits:
            raise ValueError('compressed output exceeds the materialization cap')
        return self.prefix + self.block * self.copies + self.suffix

    def state(self, max_width=1000):
        natural(max_width, 'max_width')
        if self.width > max_width:
            raise ValueError('endpoint exceeds the materialization cap')
        word = self.materialize(2 * max_width)
        if not is_dyck(word):
            raise ValueError('the supplied bits do not encode a Catalan endpoint')
        return decode_composition(word)[:-1]


@dataclass(frozen=True)
class RepeatedState:
    prefix: tuple
    block: tuple
    copies: int

    @property
    def width(self):
        return len(self.prefix) + self.copies * len(self.block)

    def at(self, index):
        natural(index, 'index')
        if index >= self.width:
            raise IndexError('coordinate outside the endpoint')
        if index < len(self.prefix):
            return self.prefix[index]
        return self.block[(index - len(self.prefix)) % len(self.block)]

    def materialize(self, max_width=1000):
        natural(max_width, 'max_width')
        if self.width > max_width:
            raise ValueError('endpoint exceeds the materialization cap')
        return self.prefix + self.block * self.copies


@dataclass(frozen=True)
class RoundingRule:
    time: int
    start: int
    step: int
    prefix: tuple
    block: tuple

    @property
    def plateau_start(self):
        """First full block with a nonempty endpoint and equal hitting times."""
        return self.start if self.prefix else self.start + self.step

    def endpoint(self, width):
        natural(width, 'width')
        if width < self.start:
            raise ValueError('width precedes the proved periodic family')
        return RepeatedState(self.prefix, self.block,
                             (width - self.start) // self.step)


@dataclass(frozen=True)
class UnaryCertificate:
    time: int
    preperiod: int
    period: int
    emissions: tuple
    loop_configuration: tuple
    work: Work

    def endpoint(self, width):
        """Decode after an infinite one tail, without finite-word flushing."""
        natural(width, 'width')
        if width < self.preperiod:
            raw = CompressedBits(''.join(self.emissions[:width]), '', 0)
        else:
            copies, remainder = divmod(width - self.preperiod, self.period)
            loop = self.emissions[self.preperiod:]
            raw = CompressedBits(''.join(self.emissions[:self.preperiod]),
                                 ''.join(loop), copies, ''.join(loop[:remainder]))
        return raw.trim_ones()

    def rounding_rule(self):
        """Return (7)'s rule only when its finite sufficient conditions hold."""
        prefix = ''.join(self.emissions[:self.preperiod])
        loop = self.emissions[self.preperiod:]
        block = ''.join(loop)
        if (not block or not is_dyck(prefix) or not is_dyck(block)
                or '0' in ''.join(loop[:-1])):
            return None
        return RoundingRule(self.time, self.preperiod, self.period,
                            decode_composition(prefix)[:-1],
                            decode_composition(block)[:-1])

    def record(self):
        return asdict(self)


def discover(time, max_letters):
    """Discover one unary orbit; pay for every layer, including empty input."""
    natural(time, 'time')
    natural(max_letters, 'max_letters')
    configuration = ('N',) * time
    seen = {configuration: 0}
    emissions = []
    transitions = 0
    for index in range(1, max_letters + 1):
        word = '10'
        after = []
        for state in configuration:
            emitted = []
            for bit in word:
                output, state = TRANSITIONS[state][bit]
                emitted.append(output)
                transitions += 1
            after.append(state)
            word = ''.join(emitted)
        configuration = tuple(after)
        emissions.append(word)
        work = Work(index, time * index, transitions, len(seen), time * len(seen))
        if configuration in seen:
            start = seen[configuration]
            return UnaryCertificate(time, start, index - start, tuple(emissions),
                                    configuration, work)
        seen[configuration] = index
    work = Work(max_letters, time * max_letters, transitions,
                len(seen), time * len(seen))
    raise LetterLimit(work)


def verify(certificate):
    """Replay with the existing cascade implementation and check full closure.

    Returns the number of verification layer dispatches. For its binary
    transitions the separate safe upper bound is twice this number.
    No supplied emission or loop configuration is accepted without replay.
    """
    natural(certificate.time, 'time')
    natural(certificate.preperiod, 'preperiod')
    natural(certificate.period, 'period')
    if not certificate.period:
        raise ValueError('a positive unary period is required')
    size = certificate.preperiod + certificate.period
    if len(certificate.emissions) != size:
        raise ValueError('wrong emission record length')
    configuration = ('N',) * certificate.time
    seen = {configuration: 0}
    for index, expected in enumerate(certificate.emissions, 1):
        configuration, emitted = cascade_feed(configuration, '10')
        if emitted != expected:
            raise ValueError('incorrect unary emission')
        if index < size:
            if configuration in seen:
                raise ValueError('record is not the first unary repetition')
            seen[configuration] = index
    if (seen.get(configuration) != certificate.preperiod
            or configuration != certificate.loop_configuration):
        raise ValueError('unary configuration does not close at the stated index')
    return certificate.time * size

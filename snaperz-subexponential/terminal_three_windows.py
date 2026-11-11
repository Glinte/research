"""Closed all-horizon laws and endpoint families for period-three windows.

No suffix tree is constructed by these queries. Counts and probabilities
can stay symbolic when their explicit output would be enormous. Ordinary
source reconstruction, when requested, is literal and charged separately.
"""

from dataclasses import dataclass
from fractions import Fraction

from arithmetic_return_family import inverse_sweep
from snaperz import catalan_number
from terminal_three_erasure import BlockEndpoint


class WindowQueryLimit(Exception):
    """An explicit output was not produced; the symbolic formula remains valid."""


def natural(value, name, minimum=0):
    if type(value) is not int or value < minimum:
        raise ValueError(f'{name} must be an integer >= {minimum}')


def count_formula(polynomial, width):
    natural(width, 'width')
    return {width - exponent: coefficient for exponent, coefficient in polynomial.items()
            if exponent <= width and coefficient}


def evaluate_count(formula, max_index=100000):
    natural(max_index, 'Catalan index cap')
    if max(formula, default=0) > max_index:
        raise WindowQueryLimit('explicit Catalan-number output cap exhausted')
    return sum(coefficient * catalan_number(index) for index, coefficient in formula.items())


@dataclass(frozen=True)
class CriticalWeight:
    numerator: int
    quarters: int

    def fraction(self, max_exponent=100000):
        natural(max_exponent, 'probability exponent cap')
        if self.quarters > max_exponent and self.numerator:
            raise WindowQueryLimit('explicit probability denominator cap exhausted')
        return Fraction(self.numerator, 4 ** self.quarters) if self.numerator else Fraction()


@dataclass(frozen=True)
class ThreeWindow:
    length: int
    phase: int
    ones: int = 2

    def __post_init__(self):
        natural(self.length, 'window length', 1)
        if type(self.phase) is not int or self.phase not in (0, 1, 2):
            raise ValueError('phase must be 0, 1, or 2')
        if type(self.ones) is not int or self.ones not in (1, 2):
            raise ValueError('one or two ones per period required')

    def bit(self, time):
        natural(time, 'time')
        if time >= self.length:
            raise IndexError('time outside the window')
        zero_phase = int((time + self.phase) % 3 == 0)
        return 1 - zero_phase if self.ones == 2 else zero_phase

    def word(self, max_length=10000):
        natural(max_length, 'word cap')
        if self.length > max_length:
            raise WindowQueryLimit('explicit word cap exhausted')
        return ''.join(str(self.bit(t)) for t in range(self.length))

    @property
    def deficit(self):
        if self.ones != 2:
            raise ValueError('the unique-suffix theorem requires two ones per period')
        return int(self.length % 3 == (self.phase + 1) % 3)

    def polynomial(self):
        """Sparse Q_w(z), with full count generating function C(z)*Q_w(z)."""
        k, c = self.length, self.phase
        if self.ones == 2:
            return {k - 1: 1, k: -1} if self.deficit else {k: 1}
        # All one-one patterns contain the forbidden 1001 by length six.
        short = {
            1: ({1: 1}, {0: 1, 1: -1}, {0: 1, 1: -1}),
            2: ({2: 1}, {0: 1, 1: -1, 2: -1}, {2: 1}),
            3: ({3: 1}, {3: 1}, {2: 1, 3: -1}),
            4: ({}, {4: 1}, {4: 1}),
            5: ({}, {4: 1, 5: -1}, {}),
        }
        return dict(short[k][c]) if k <= 5 else {}

    def count_formula(self, width):
        return count_formula(self.polynomial(), width)

    def count(self, width, max_index=100000):
        return evaluate_count(self.count_formula(width), max_index)

    def critical(self):
        # Only bounded exponent differences occur in the closed nonzero laws.
        numerator = sum(coefficient * 4 ** (self.length - exponent)
                        for exponent, coefficient in self.polynomial().items())
        return CriticalWeight(numerator, self.length)

    def suffix(self):
        """Unique length-k suffix at the endpoint, possibly after left zero padding."""
        if self.ones != 2:
            raise ValueError('the unique-suffix theorem requires two ones per period')
        k, inverse_phase = self.length, (1 - self.length - self.phase) % 3
        if inverse_phase == 0:
            copies, remainder = divmod(k, 3)
            return BlockEndpoint((1, 2, 0), copies, prefix=((), (0,), (2, 0))[remainder])
        if inverse_phase == 1:
            copies, remainder = divmod(k, 3)
            return BlockEndpoint((2, 0, 1), copies, prefix=((), (1,), (0, 1))[remainder])
        copies, remainder = divmod(k - 1, 3)
        return BlockEndpoint((2, 0, 1), copies, prefix=((), (1,), (0, 1))[remainder], tail=(1,))

    def balanced_tail(self):
        """Remove the leading zero exactly when the suffix has deficit one."""
        suffix = self.suffix()
        if not self.deficit:
            return suffix
        assert suffix.prefix and suffix.prefix[0] == 0
        return BlockEndpoint(suffix.block, suffix.copies, suffix.tail, suffix.prefix[1:])

    @property
    def clock(self):
        return self.length - 1

    @property
    def terminal_visits(self):
        """Post-sweep ones during the interval, excluding its initial state."""
        if self.ones != 2:
            raise ValueError('the interval family requires two ones per period')
        return self.clock - (self.clock + self.phase) // 3


def aggregate_polynomial(length, both_weights=False):
    """Union of distinct phase words, not a sum counting duplicate short words."""
    natural(length, 'window length', 1)
    if both_weights:
        if length <= 2:
            return {0: 1}
        if length == 3:
            return {2: 2, 3: 2}
        if length == 4:
            return {3: 1, 4: 3}
        if length == 5:
            return {4: 2}
    elif length == 1:
        return {0: 1}
    return {length - 1: 1, length: 1}


def run_count(width, length, both_weights=False, max_index=100000):
    """States whose longest matching initial period-three run has this length."""
    current = aggregate_polynomial(length, both_weights)
    for exponent, coefficient in aggregate_polynomial(length + 1, both_weights).items():
        current[exponent] = current.get(exponent, 0) - coefficient
    return evaluate_count(count_formula(current, width), max_index)


def construct_interval(window, prefix, *, max_width=10000, work=None):
    """Build I^(k-1)(prefix||tail) literally; this is not a fast inverse power."""
    if not isinstance(window, ThreeWindow) or window.ones != 2:
        raise ValueError('a two-one ThreeWindow is required')
    natural(max_width, 'explicit width cap')
    prefix, surplus = tuple(prefix), 0
    for a in prefix:
        natural(a, 'occupancy')
        surplus += a - 1
        if surplus < 0:
            raise ValueError('Catalan prefix required')
    if surplus or window.deficit and prefix and prefix[-1] != 0:
        raise ValueError('Catalan prefix, ending in zero in deficit-one mode, required')
    tail = window.balanced_tail()
    if len(prefix) + tail.width > max_width:
        raise WindowQueryLimit('explicit interval endpoint cap exhausted')
    endpoint = prefix + tail.materialize(max_width)
    source = endpoint
    for _ in range(window.clock):
        source = inverse_sweep(source)
        if work is not None:
            work['inverse_sweeps'] = work.get('inverse_sweeps', 0) + 1
            work['inverse_gates'] = work.get('inverse_gates', 0) + max(0, len(source) - 1)
    return dict(source=source, endpoint=endpoint, clock=window.clock,
                terminal_visits=window.terminal_visits)

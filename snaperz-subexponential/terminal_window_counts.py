"""All-width counts of fixed terminal windows, by an inverse light cone.

This enumerates Catalan(k+1) suffixes for a k-bit window, not a width-n
orbit. Its construction is exponential in the observation horizon k.
Counts concern the entire Catalan domain, not the canonical cycle.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from math import comb

from arithmetic_return_family import inverse_sweep
from snaperz import catalan_number, states


class WindowLimit(Exception):
    """The certificate was not constructed within the supplied caps."""


def suffix_history(suffix, work=None):
    """Chronological word from the backwards light cone of this suffix.

    There are len(suffix) observations. Reversing the inverse history
    gives a forward history at its earlier endpoint. The first cell of
    each updated cone can be discarded before the next observation.
    """
    current, backward = tuple(suffix), []
    while current:
        backward.append(str(current[-1]))
        assert current[-1] in (0, 1)
        if len(current) > 1:
            if work is not None:
                work['cone_sweeps'] += 1
                work['cone_gates'] += len(current) - 1
            current = inverse_sweep(current)[1:]
        else:
            current = ()
    return ''.join(reversed(backward))


def prefix_count(length, excess):
    """Nonnegative ballot prefixes with this many cells and excess mass."""
    if length < 0 or excess < 0:
        return 0
    if length == 0:
        return int(excess == 0)
    # [z^(length-1)] C(z)^(excess+2).
    return (excess + 2) * comb(2 * length + excess, length - 1) // (2 * length + excess)


def boundary_transition(height, occupancy):
    """Limiting right-to-left suffix kernel, with height = mass deficit."""
    if type(height) is not int or height < 0 or type(occupancy) is not int or occupancy < 0:
        raise ValueError('nonnegative integer height and occupancy required')
    if occupancy > height + 1:
        return Fraction()
    return Fraction(height + 3 - occupancy, (height + 2) * 2 ** (occupancy + 1))


def sample_window(horizon, rng, work=None):
    """Exactly sample the limiting full-domain terminal-window law.

    rng must supply unbiased getrandbits. No orbit or empirical training
    distribution is used. Rejection sampling terminates almost surely;
    expected random-bit use and elementary work are polynomial in horizon.
    """
    if type(horizon) is not int or horizon < 1:
        raise ValueError('positive integer observation horizon required')
    work = Counter() if work is None else work
    height, backward = 0, []
    for _ in range(horizon):
        total = (height + 2) * 2 ** (height + 2)
        bits = (total - 1).bit_length()
        while True:
            draw = rng.getrandbits(bits)
            work['random_draws'] += 1
            work['random_bits'] += bits
            if draw < total:
                break
        for occupancy in range(height + 2):
            work['kernel_weights'] += 1
            weight = (height + 3 - occupancy) * 2 ** (height + 1 - occupancy)
            if draw < weight:
                break
            draw -= weight
        else:
            raise AssertionError('boundary weights did not sum to one')
        backward.append(occupancy)
        height += 1 - occupancy
    return suffix_history(tuple(reversed(backward)), work)


def _power_normal_form(power):
    """Laurent polynomials P,Q with C^power=P+Q*C and z*C^2=C-1."""
    previous, current = ({0: 1}, {}), ({}, {0: 1})
    if power == 0:
        return previous
    for _ in range(2, power + 1):
        following = []
        for a, b in zip(current, previous):
            values = defaultdict(int)
            for exponent, value in a.items():
                values[exponent - 1] += value
            for exponent, value in b.items():
                values[exponent - 1] -= value
            following.append({e: v for e, v in values.items() if v})
        previous, current = current, tuple(following)
    return current


@dataclass(frozen=True)
class WindowCounts:
    horizon: int
    # coefficients[word][h] counts valid suffixes with deficit h.
    coefficients: dict
    # All widths 1,...,horizon; width horizon comes from deficit zero.
    small_counts: dict
    work: dict

    def _word(self, word):
        if not isinstance(word, str) or len(word) != self.horizon or set(word) - {'0', '1'}:
            raise ValueError('one binary word of the compiled horizon required')

    def count(self, word, width):
        self._word(word)
        if type(width) is not int or width < 1:
            raise ValueError('positive integer width required')
        if width <= self.horizon:
            return self.small_counts.get(word, {}).get(width, 0)
        return sum(count * prefix_count(width - self.horizon, deficit)
                   for deficit, count in self.coefficients.get(word, {}).items())

    def density(self, word):
        """Exact limit under a uniformly chosen width-n Catalan state."""
        self._word(word)
        return sum((Fraction(count * (h + 2), 2 ** (2 * self.horizon + 1 - h))
                    for h, count in self.coefficients.get(word, {}).items()), Fraction())

    def forbidden(self, word):
        """All-width absence, including widths smaller than the light cone."""
        self._word(word)
        return not self.coefficients.get(word) and not self.small_counts.get(word)

    def normal_form(self, word):
        """Polynomial dictionaries P,Q: sum_n count(word,n)*z^n=P+Q*C."""
        self._word(word)
        polynomial = defaultdict(int, self.small_counts.get(word, {}))
        catalan = defaultdict(int)
        for h, count in self.coefficients.get(word, {}).items():
            p, q = _power_normal_form(h + 2)
            for target, source in ((polynomial, p), (catalan, q)):
                for exponent, coefficient in source.items():
                    target[exponent + self.horizon + 1] += count * coefficient
        assert all(e >= 0 for e in polynomial.keys() | catalan.keys())
        return ({e: v for e, v in sorted(polynomial.items()) if v},
                {e: v for e, v in sorted(catalan.items()) if v})


def compile_windows(horizon, *, max_states=200000, max_gates=20000000):
    if type(horizon) is not int or horizon < 1:
        raise ValueError('positive integer observation horizon required')
    if any(type(cap) is not int or cap < 1 for cap in (max_states, max_gates)):
        raise ValueError('positive integer construction caps required')
    # Reject before any state enumeration. These are exact ledger totals.
    representatives = catalan_number(horizon + 1)
    small = sum(catalan_number(n) for n in range(1, horizon))
    gates = (representatives * horizon * (horizon - 1) // 2
             + (horizon - 1) * sum(catalan_number(n) * (n - 1)
                                    for n in range(1, horizon)))
    if representatives + small > max_states:
        raise WindowLimit('Catalan state cap exhausted before construction')
    if gates > max_gates:
        raise WindowLimit('inverse gate cap exhausted before construction')
    work = Counter()
    coefficients, small_counts = defaultdict(Counter), defaultdict(Counter)
    for state in states(horizon + 1):
        work['suffix_representatives'] += 1
        work['generated_coordinates'] += horizon + 1
        suffix = state[1:]
        word = suffix_history(suffix, work)
        deficit = horizon - sum(suffix)
        coefficients[word][deficit] += 1
        if deficit == 0:
            small_counts[word][horizon] += 1
    for n in range(1, horizon):
        for state in states(n):
            work['small_states'] += 1
            work['generated_coordinates'] += n
            current, bits = state, []
            for j in range(horizon):
                bits.append(str(current[-1]))
                if j + 1 < horizon:
                    work['small_inverse_sweeps'] += 1
                    work['small_inverse_gates'] += n - 1
                    current = inverse_sweep(current)
            small_counts[''.join(reversed(bits))][n] += 1
    assert work['suffix_representatives'] + work['small_states'] == representatives + small
    assert work['cone_gates'] + work['small_inverse_gates'] == gates
    return WindowCounts(horizon,
                        {w: dict(c) for w, c in sorted(coefficients.items())},
                        {w: dict(c) for w, c in sorted(small_counts.items())}, dict(work))

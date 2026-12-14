"""Exact width polynomials for motions of the last particle.

All constructions enumerate the stopped basin, so they are intended for
finite checks. Long excursions are counted once per start, in linear time.
"""

from collections import Counter
from fractions import Fraction
from math import comb
from typing import NamedTuple

from peak_gap_tree import Component


def charts(width):
    if type(width) is not int or width < 1:
        raise ValueError("positive width required")
    chart = Component.packed(1)
    yield chart
    for _ in range(1, width):
        chart = chart.extend()
        yield chart


def motion(chart, phase, steps):
    """Forward increments on one ordinary lap, with wraparound."""
    out = []
    for _ in range(steps):
        j = chart.ordinary[phase]
        out.append(chart.site[j] - chart.site[phase])
        phase = j
    return tuple(out)


def motion_polynomials(steps, width=None):
    """Map each increment word to its normalized coefficients in ascending order.

    By default compute all coefficients, including zeros up to degree steps.
    Smaller width truncates after degree width-1. Larger width checks the
    vanishing tail without assuming the theorem.
    """
    if type(steps) is not int or steps < 0:
        raise ValueError("nonnegative observation length required")
    if width is None:
        width = steps+1
    counts, terms = [], []
    for chart in charts(width):
        counts.append(len(chart.site))
        coeff = Counter(motion(chart, j, steps) for j in range(len(chart.site)))
        for i, old in enumerate(reversed(terms), start=1):
            for word, c in old.items():
                coeff[word] -= counts[i]*c
        terms.append({word: c for word, c in coeff.items() if c})
    return {word: tuple(t.get(word, 0) for t in terms)
            for word in set().union(*terms)}


def count_words(coefficients, sizes, n):
    """Recover width-n counts using the nonempty domain sizes, starting at one."""
    if type(n) is not int or not 1 <= n <= len(sizes):
        raise ValueError("width outside available table")
    return sum(sizes[n-1-i]*c for i, c in enumerate(coefficients[:n]))


def excursion_lengths(chart):
    """Histogram of strict falls and the first returns to their initial level."""
    seen = bytearray(len(chart.site))
    result = Counter()
    for i in range(len(seen)):
        if seen[i]:
            continue
        lap = []
        while not seen[i]:
            seen[i] = 1
            lap.append(chart.site[i])
            i = chart.ordinary[i]
        pending = []
        for j in range(2*len(lap)):
            b = lap[j % len(lap)]
            while pending and pending[-1][1] <= b:
                start, _ = pending.pop()
                if j-start > 1:
                    result[j-start] += 1
            if j < len(lap):
                pending.append((j, b))
        assert not pending
    return result


def free_polynomial(horizon, width=None):
    """Normalized polynomial for a free final cut at times 0 through horizon.

    Equivalently the last particle stays still for horizon+1 moves.
    Evaluate all the earlier excursion tails by a single weighted count.
    """
    if type(horizon) is not int or horizon < 0:
        raise ValueError("nonnegative horizon required")
    if width is None:
        width = horizon+2
    sizes, reduced = [], []
    for chart in charts(width):
        n = len(sizes)
        sizes.append(len(chart.site))
        total = sum(min(horizon, length-1)*count
                    for length, count in excursion_lengths(chart).items())
        reduced.append(total - sum(sizes[n-i]*c for i, c in enumerate(reduced)))
    return (1,) + tuple(-c - 2*(i == 0) for i, c in enumerate(reduced[:-1]))


def ballot_mass(start, steps, end):
    """Critical gap walk from start to end with no negative intermediate sum."""
    if any(type(x) is not int or x < 0 for x in (start, steps, end)):
        raise ValueError("nonnegative integer heights and duration required")
    if steps == 0 or end > start+steps:
        return Fraction(start == end)
    bits = 2*steps+start-end
    paths = comb(bits-1, steps-1) - comb(bits-1, steps+start+1)
    return Fraction(paths, 1 << bits)


class Critical(NamedTuple):
    width: int
    survive: Fraction
    conditioned: Fraction
    capped_mean: Fraction
    stopped_square: Fraction
    surviving_square: Fraction


def critical_prefixes(width):
    """One result per n=1..width. Survivors have N>=n, the cap is n-1.

    Compute the two survival laws directly from the current terminal sites.
    The stopped second moment uses only the orbit maxima at smaller widths.
    """
    capped = stopped = Fraction(0)
    for chart in charts(width):
        n = chart.width
        s = a = q = 0
        for b, count in Counter(chart.site).items():
            height = n-1-b
            weight = count << height
            s += weight
            a += weight*(height+2)
            q += weight*height**2
        scale = 4**(n-1)
        survive = Fraction(s, scale)
        yield Critical(n, survive, Fraction(a, 2*scale), capped, stopped,
                       Fraction(q, scale))
        capped += survive
        stopped += Fraction(sum((count << d)*(d*d - 4*d + 6)
                                for d, count in chart.census().items()), 4*scale)


def ring_activation(state):
    """Time when all ring sites have been occupied and the final new sites.

    Return None if a site is permanently zero. Finite check by direct orbit.
    """
    from ring_dynamics import occupancy, ring_inverse

    state = occupancy(state)
    seen = set()
    missing = set(range(len(state)))
    while state not in seen:
        new = {i for i in missing if state[i]}
        missing.difference_update(new)
        if not missing:
            return len(seen), frozenset(new)
        seen.add(state)
        state = ring_inverse(state)
    return None


def activation_parts(state):
    """Erodible factorization by weak records from the right, or None.

    At each pair (h, word), the terminal cell alone is last to activate
    in the isolated word, with activation time h. This literal check can
    take a full period.
    """
    from cut_reflection import inverse_sweep

    state = tuple(state)
    if any(type(a) is not int or a < 0 for a in state) or sum(state) != len(state):
        raise ValueError("nonnegative row of mass equal to width required")
    times = [-1]*len(state)
    pending = set(range(len(state)))
    x = state
    h = 0
    while pending:
        for i in [i for i in pending if x[i]]:
            pending.remove(i)
            times[i] = h
        if not pending:
            break
        x = inverse_sweep(x)
        if x == state:
            return None
        h += 1
    ends = []
    high = 0
    for i in reversed(range(len(state))):
        if times[i] >= high:
            ends.append(i+1)
            high = times[i]
    start = 0
    parts = []
    for end in reversed(ends):
        parts.append((times[end-1], state[start:end]))
        start = end
    return tuple(parts)

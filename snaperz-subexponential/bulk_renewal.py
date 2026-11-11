"""Exact pointed Catalan blocks seen by a typical subcritical bulk cell.

No orbit is enumerated to obtain the sample. The returned offset includes
the final permanent separator, at offset len(state). See bulk-renewal.md.
"""

from collections import Counter
from fractions import Fraction
from math import comb

from bulk_stationary import geometric
from inverse_defect_timer import catalan
from section_return_sampling import uniform_below


def subcritical(q):
    q = geometric(q)
    if q >= Fraction(1, 2):
        raise ValueError('subcritical geometric parameter 0 <= q < 1/2 required')
    return q


def statistics(q):
    q = subcritical(q)
    z = q * (1 - q)
    return dict(separator_density=(1 - 2 * q) / (1 - q),
                mean_block_width_at_separator=q / (1 - 2 * q),
                mean_block_width_at_cell=2 * z / (1 - 2 * q) ** 2,
                mean_sampled_vertices=1 + 2 * z / (1 - 2 * q) ** 2)


def width_probability(q, width):
    q = subcritical(q)
    if type(width) is not int or width < 0:
        raise ValueError('nonnegative integer width required')
    return (1 - 2 * q) * comb(2 * width, width) * (q * (1 - q)) ** width


def width_tail_bound(q, width):
    """Upper bound on Pr(M>width); M excludes the separator."""
    q = subcritical(q)
    if type(width) is not int or width < 0:
        raise ValueError('nonnegative integer width required')
    lam = 4 * q * (1 - q)
    return min(Fraction(1), (1 - 2 * q) * lam ** (width + 1) / (1 - lam))


def pointed_probability(q, state, offset):
    q, state = subcritical(q), catalan(state)
    if type(offset) is not int or not 0 <= offset <= len(state):
        raise ValueError('offset must index the block including its separator')
    return (1 - 2 * q) * (q * (1 - q)) ** len(state)


def _geometric_draw(q, rng, work):
    result = 0
    while True:
        work['bernoulli_trials'] += 1
        if uniform_below(rng, q.denominator, work) >= q.numerator:
            return result
        result += 1


def sample_pointed(q, rng, work=None):
    """Uncapped exact sampler; terminates almost surely for q<1/2.

    This generates the containing block and its marked cell, not a
    finite-read certificate of all separators in an externally supplied line.
    """
    q = subcritical(q)
    if work is None:
        work = Counter()
    depth = _geometric_draw(q / (1 - q), rng, work)
    stack, degrees, offset = [depth], [], None
    while stack:
        remaining = stack.pop()
        if remaining is not None and remaining > 0:
            # Size-biased geometric offspring: 1+Geom(q)+Geom(q).
            degree = 1 + _geometric_draw(q, rng, work) + _geometric_draw(q, rng, work)
            child = uniform_below(rng, degree, work)
        else:
            degree, child = _geometric_draw(q, rng, work), None
        if remaining == 0:
            offset = len(degrees)
        degrees.append(degree)
        work['offspring_vertices'] += 1
        for j in range(degree - 1, -1, -1):
            stack.append(remaining - 1 if child == j else None)
            work['child_tasks'] += 1
    assert offset is not None and degrees[-1] == 0
    work['samples'] += 1
    return dict(state=tuple(degrees[:-1]), offset=offset, marked_depth=depth)

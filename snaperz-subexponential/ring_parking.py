"""Abelian parking coordinates and the exact Snaperz current cocycle.

At mass <= width, retain one particle per site and route surplus clockwise.
See ring-parking.md. Parking is a separate terminating process; it does not
replace Snaperz time evolution or compute its period.
"""

from collections import Counter
from fractions import Fraction
from math import comb

from ring_dynamics import occupancy
from ring_spatial_basin import dyadic_part


def parking(state, work=None):
    """Return stable occupancies and the least legal firing counts in O(N)."""
    x = occupancy(state)
    if sum(x) > len(x):
        raise ValueError('mass at most width required')
    if work is None:
        work = Counter()
    height = minimum = cut = 0
    for i, a in enumerate(x, 1):
        height += a - 1
        if height < minimum:
            minimum, cut = height, i
        work['parking_cut_coordinates'] += 1
    cut %= len(x)
    queue, fired = 0, [0] * len(x)
    for j in range(len(x)):
        i = (cut + j) % len(x)
        queue = max(0, queue + x[i] - 1)
        fired[i] = queue
        work['parking_queue_coordinates'] += 1
    assert queue == 0
    stable = tuple(a + fired[i - 1] - fired[i] for i, a in enumerate(x))
    work['parking_output_coordinates'] += len(x)
    return dict(stable=stable, odometer=tuple(fired))


def critical_from_height(height):
    """Invert normalized critical parking coordinates; reject illegal slopes."""
    h = occupancy(height)
    if min(h) != 0:
        raise ValueError('normalized height must have minimum zero')
    x = tuple(1 + a - h[i - 1] for i, a in enumerate(h))
    if min(x) < 0:
        raise ValueError('cyclic height may descend by at most one per cell')
    return x


def critical_height_step(height, work=None):
    """Radius-one height update, with the all-zero-height correction."""
    h = occupancy(height)
    x = critical_from_height(h)
    if work is None:
        work = Counter()
    answer = []
    for i, a in enumerate(x):
        if a == 0:
            value = h[i]
        elif x[(i + 1) % len(x)] == 0:
            value = h[i - 1]
        else:
            value = h[i] + 1
        answer.append(value)
        work['critical_height_coordinates'] += 1
    correction = int(not any(h))
    if correction:
        answer = [a - 1 for a in answer]
    return dict(height=tuple(answer), all_one_step=correction)


def pinned_height_step(height, work=None):
    """Ordinary Catalan inverse: same local update with the final height pinned."""
    h = occupancy(height)
    if h[-1] != 0:
        raise ValueError('Catalan height must end at zero')
    x = critical_from_height(h)
    if work is None:
        work = Counter()
    result = critical_height_step(h, work)
    correction = result['all_one_step']
    answer = tuple(v + correction for v in result['height'][:-1]) + (0,)
    return dict(height=answer, terminal_one=int(x[-1] == 1))


def current_from_endpoints(source, target, *, all_one_steps=0, work=None):
    """Current along a supplied valid trajectory with a supplied dwell count.

    Does NOT establish reachability, compute a missing endpoint, or discover
    time spent at all ones. Equality of parked outputs is only a necessary
    reachability check. Count all-one source states, excluding the endpoint.
    """
    x, y = occupancy(source), occupancy(target)
    if len(x) != len(y) or sum(x) != sum(y):
        raise ValueError('equal width and mass required')
    if type(all_one_steps) is not int or all_one_steps < 0:
        raise ValueError('nonnegative integer all-one dwell count required')
    a, b = parking(x, work), parking(y, work)
    if a['stable'] != b['stable']:
        raise ValueError('parked configurations differ; no such trajectory exists')
    if all_one_steps and y != (1,) * len(y):
        raise ValueError('positive all-one dwell requires all-one endpoint')
    return tuple(u - v - all_one_steps for u, v in zip(a['odometer'], b['odometer']))


def uniform_critical_current(width, basin, work=None):
    """Mean long-time edge current for uniform critical initial state.

    Requires a complete constructed basin whose base covers the dyadic part
    of width. Width is explicit: the exact denominator has Theta(width) bits.
    Construction of the supplied catalogue is separate and must be charged.
    """
    required = dyadic_part(width)
    if not basin.complete or basin.width < required:
        raise ValueError('complete all-one basin covering the dyadic width required')
    if work is None:
        work = Counter()
    size = 0
    for record in basin.records:
        if required % record['period'] == 0:
            size += record['period']
        work['basin_records_scanned'] += 1
    total = comb(2 * width - 1, width - 1)
    work['binomial_evaluations'] += 1
    work['shell_count_bits'] += total.bit_length()
    return dict(width=width, dyadic_width=required, basin_size=size,
                total_states=total, mean_current=Fraction(-size, total))

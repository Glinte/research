"""Exact periodic-boundary inverse dynamics, predecessors, and shell counts.

See ring-predecessors.md. Constant-state predecessor recognition does not
compute a canonical orbit or its period.
"""

from collections import Counter
from math import comb

from bulk_stationary import flux, gate


CARRIER_MAPS = ((0, 0, 1), (1, 0, 2), (2, 0, 2))


def occupancy(state):
    state = tuple(state)
    if not state or any(type(a) is not int or a < 0 for a in state):
        raise ValueError('nonempty nonnegative integer occupancy word required')
    return state


def ring_inverse(state, work=None):
    state = occupancy(state)
    if work is None:
        work = Counter()
    n = len(state)
    currents = tuple(flux(state[i], state[(i + 1) % n]) for i in range(n))
    work['ring_flux_edges'] += n
    work['ring_coordinate_updates'] += n
    return tuple(a + currents[i - 1] - currents[i] for i, a in enumerate(state))


def carrier_map(state, work=None):
    """Map on the three carrier categories 0, 1, >=2 after one circuit."""
    state = occupancy(state)
    if work is None:
        work = Counter()
    result = (0, 1, 2)
    for i in range(len(state)):
        local = CARRIER_MAPS[min(state[(i + 1) % len(state)], 2)]
        result = tuple(local[c] for c in result)
        work['carrier_category_transitions'] += 3
    return result


def preimage_count(state, work=None):
    return sum(i == c for i, c in enumerate(carrier_map(state, work)))


def critical_certificate(state):
    """At mass=width, a binary height profile decides every nonunique case."""
    state = occupancy(state)
    if sum(state) != len(state):
        raise ValueError('mass equal to width required')
    height = 0
    minimum = maximum = None
    minima = 0
    for a in state:
        height += a - 1
        if minimum is None or height < minimum:
            minimum, minima = height, 1
        elif height == minimum:
            minima += 1
        if maximum is None or height > maximum:
            maximum = height
    span = maximum - minimum
    count = (3 if len(state) % 2 == 0 else 1) if span == 0 else (
        2 if minima % 2 == 0 else 0) if span == 1 else 1
    return dict(preimages=count, height_span=span, minimum_positions=minima)


def predecessors(state, work=None):
    """All distinct ring predecessors, in at most six gates per input cell."""
    state = occupancy(state)
    if work is None:
        work = Counter()
    n = len(state)
    values = [0, 1, 2]
    for i in range(n):
        b = state[(i + 1) % n]
        values = [gate(c, b)[1] for c in values]
        work['carrier_gates'] += 3
    results = []
    for category, value in enumerate(values):
        if min(value, 2) != category:
            continue
        carrier, output = value, []
        for i in range(n):
            a, carrier = gate(carrier, state[(i + 1) % n])
            output.append(a)
            work['predecessor_gates'] += 1
        assert carrier == value
        results.append(tuple(output))
    return tuple(results)


def decompose_subcritical(state, work=None):
    """Unique cyclic Catalan-plus-zero forest when total mass is below width.

    The choice of first block is an output convention. Separator positions
    and their subsequent block intervals are intrinsic and invariant.
    """
    state = occupancy(state)
    n = len(state)
    if sum(state) >= n:
        raise ValueError('mass strictly below width required')
    if work is None:
        work = Counter()
    height = minimum = cut = 0
    for i, a in enumerate(state, 1):
        height += a - 1
        if height < minimum:
            minimum, cut = height, i
        work['cut_scan_coordinates'] += 1
    cut %= n
    blocks, current, height, start = [], [], 0, cut
    for j in range(n):
        i = (cut + j) % n
        a = state[i]
        height += a - 1
        work['forest_coordinates'] += 1
        if height == -1:
            assert a == 0
            blocks.append(dict(start=start, separator=i, state=tuple(current)))
            current, height, start = [], 0, (i + 1) % n
        else:
            assert height >= 0
            current.append(a)
    assert not current and height == 0 and len(blocks) == n - sum(state)
    return tuple(blocks)


def shell_preimage_counts(width, mass):
    """Numbers of states with 0,1,2,3 predecessors, without state enumeration.

    O(width) binomial terms. width is not treated as a compressed binary
    repetition parameter; mass may be large and is used only in arithmetic.
    """
    if type(width) is not int or width < 1 or type(mass) is not int or mass < 0:
        raise ValueError('positive integer width and nonnegative integer mass required')
    excess, missing = mass - width, 0
    if excess >= 0:
        for k in range(1, width // 2 + 1):
            matchings = width * comb(width - k, k) // (width - k)
            missing += matchings * 2 ** (k - 1) * comb(excess + k - 1, k - 1)
    triple = int(excess == 0 and width % 2 == 0)
    total = comb(mass + width - 1, width - 1)
    return {0: missing, 1: total - 2 * missing + triple,
            2: missing - 2 * triple, 3: triple}


def carrier_monoid():
    seen, pending = {(0, 1, 2)}, [(0, 1, 2)]
    while pending:
        f = pending.pop()
        for local in CARRIER_MAPS:
            h = tuple(local[c] for c in f)
            if h not in seen:
                seen.add(h)
                pending.append(h)
    return tuple(sorted(seen))


def critical_section_states(width):
    """All 2^width-1 critical targets of height range at most one.

    This is explicit exponential enumeration, not a succinct membership test.
    """
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')
    yield (1,) * width
    for mask in range(1, 2 ** width - 1):
        h = tuple((mask >> i) & 1 for i in range(width))
        yield tuple(1 + h[i] - h[i - 1] for i in range(width))


def critical_first_return(state, sweep_cap=10000, work=None):
    """Exact first return to binary height, or a censored lower bound.

    Count coordinate-last equal to one at positive times 1,...,elapsed.
    All gaps are still constructed by literal sweeps. None is a proved
    terminating uncapped mode, not a promise of a fast computation.
    """
    state = occupancy(state)
    if critical_certificate(state)['height_span'] > 1:
        raise ValueError('critical binary-height section input required')
    if sweep_cap is not None and (type(sweep_cap) is not int or sweep_cap < 0):
        raise ValueError('nonnegative integer sweep cap or None required')
    if work is None:
        work = Counter()
    x, elapsed, visits = state, 0, 0
    while sweep_cap is None or elapsed < sweep_cap:
        x = ring_inverse(x, work)
        elapsed += 1
        visits += x[-1] == 1
        work['return_sweeps'] += 1
        work['height_query_coordinates'] += len(x)
        if critical_certificate(x)['height_span'] <= 1:
            return dict(status='complete', endpoint=x, clock=elapsed,
                        observed_one_visits=visits, parity=visits % 2)
    return dict(status='censored', current_state=x, elapsed=elapsed,
                clock_lower_bound=elapsed + 1, partial_observed_one_visits=visits,
                partial_parity=visits % 2)

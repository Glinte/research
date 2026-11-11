"""Exact certificates against pair-marginal occupation-count relaxations.

No optimizer is used by this module. All certificate checks use integers
and Fractions. The all-width lift is proved in pair-marginal-obstruction.md.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product

from snaperz import sweep


BASE_WIDTH = 16
HORIZON = 435
INTEGER_DELTA = ((71, 1), (103, -1), (169, -1), (177, 1),
                 (203, 1), (247, -1), (347, -1), (379, 1))
BOUNDED_DENOMINATOR = 287
BOUNDED_DELTA = (
    (10, 232), (18, 14), (24, 41), (30, -55), (34, -23), (35, 14),
    (38, 64), (42, -232), (46, 23), (47, -14), (50, 14), (56, 41),
    (62, -55), (64, 134), (70, 64), (71, 6), (72, -67), (73, -14),
    (74, 55), (78, 45), (96, -41), (97, 23), (98, -23), (99, -24),
    (102, 57), (103, -6), (105, 14), (106, -55), (108, 5), (110, 41),
    (111, -23), (126, 9), (130, -41), (131, 23), (139, -14), (140, 5),
    (144, 18), (145, -9), (148, -14), (160, 55), (162, -32), (164, -255),
    (165, 38), (166, 9), (169, -6), (172, 232), (174, 14), (176, -18),
    (177, -80), (196, -134), (198, 232), (200, -9), (202, -121), (203, 6),
    (204, 67), (205, 14), (207, -14), (210, -45), (230, 9), (232, 93),
    (233, -34), (235, 24), (238, -57), (240, 67), (242, -232), (243, 14),
    (244, -14), (246, 63), (247, 80), (264, -9), (266, 41), (267, 34),
    (268, 23), (272, -64), (275, 14), (276, 41), (280, 9), (290, -41),
    (298, 41), (299, -23), (300, 23), (301, -14), (309, 14), (310, -5),
    (312, -41), (313, 23), (328, -9), (332, 32), (333, -57), (334, 23),
    (335, -38), (340, -67), (342, 50), (346, -9), (347, 89), (362, 9),
    (364, -93), (365, 34), (370, 57), (373, -14), (374, -41), (375, -14),
    (378, -86), (379, -66), (394, -9), (398, 232), (406, -55), (414, -14),
    (420, -41), (426, 55), (430, -232),
)
INTEGER_TOTAL_DENOMINATOR = 91544
INTEGER_TOTAL_DELTA = tuple((t, 316*value) for t, value in BOUNDED_DELTA)
CUBE_BLOCKS = (
    ((2, 0, 2, 0, 2), (2, 0, 4, 0, 0)),
    ((1, 1, 0, 2, 3, 1), (1, 1, 0, 4, 0, 2)),
    ((0, 2, 0, 0, 0), (1, 1, 0, 0, 0)),
)
CUBE_TIMES = (379, 347, 247, 177, 103, 71, 203, 169)


def canonical_cycle(width, cap=1000000):
    """Construct a complete root cycle, explicitly charging its length."""
    if type(width) is not int or width < 1 or type(cap) is not int or cap < 1:
        raise ValueError('positive integer width and cap required')
    root = current = (width,)+(0,)*(width-1)
    orbit = []
    for _ in range(cap):
        orbit.append(current)
        current = sweep(current)
        if current == root:
            return orbit
    raise TimeoutError('canonical cycle construction reached its cap')


def initial_history(width, horizon=HORIZON):
    """Literal states at times 0,...,horizon starting from all ones."""
    if type(width) is not int or width < 1 or type(horizon) is not int or horizon < 0:
        raise ValueError('positive width and nonnegative integer horizon required')
    history = [(1,)*width]
    for _ in range(horizon):
        history.append(sweep(history[-1]))
    return history


def cumulative_profile(delta, denominator, horizon=HORIZON):
    """Return integer cumulative removals; weight at t is 1-removal[t]/D."""
    if type(denominator) is not int or denominator < 1:
        raise ValueError('positive integer denominator required')
    delta = list(delta)
    if (any(type(t) is not int or type(v) is not int or not 0 <= t <= horizon
            or v == 0 for t, v in delta)
            or any(a[0] >= b[0] for a, b in zip(delta, delta[1:]))):
        raise ValueError('sorted distinct times and nonzero integer changes required')
    changes = dict(delta)
    cumulative, removals = 0, []
    for t in range(horizon+1):
        cumulative += changes.get(t, 0)
        removals.append(cumulative)
    if cumulative:
        raise ValueError('changes must sum to zero')
    return {'removal_numerators': removals, 'denominator': denominator,
            'minimum_weight': Fraction(denominator-max(removals), denominator),
            'maximum_weight': Fraction(denominator-min(removals), denominator),
            'mass_removed': Fraction(sum(removals), denominator)}


def histogram_residual(history, delta, coordinates, parity=False):
    """Signed marginal of the selected states, using exact integers."""
    residual = Counter()
    for t, coefficient in delta:
        value = tuple(history[t][i] for i in coordinates)
        if parity:
            value = (t % 2,)+value
        residual[value] += coefficient
    return {key: value for key, value in residual.items() if value}


def verify_pair_trade(history, delta, require_parity=True):
    """Check all unary/pair histograms and parity-conditioned unary ones."""
    width = len(history[0])
    if any(len(x) != width for x in history) or sum(value for _, value in delta):
        raise ValueError('uniform state widths and zero total charge required')
    queries = updates = 0
    windows = [(i,) for i in range(width)]+list(combinations(range(width), 2))
    for window in windows:
        if histogram_residual(history, delta, window):
            raise ValueError('nonzero coordinate marginal')
        queries += 1
        updates += len(delta)
    if require_parity:
        for window in [()]+[(i,) for i in range(width)]:
            if histogram_residual(history, delta, window, parity=True):
                raise ValueError('nonzero parity-conditioned marginal')
            queries += 1
            updates += len(delta)
    return {'histogram_queries': queries, 'signed_histogram_updates': updates,
            'signed_states': len(delta), 'exact_zero_residuals': True}


def verify_pair_trade_by_column_types(history, delta):
    """Check every pair via identical coordinate histories on the support.

    This avoids repeating identical checks for repeated physical blocks.
    It consumes a supplied history; it does not construct an orbit faster.
    """
    width = len(history[0])
    if any(len(x) != width for x in history) or sum(v for _, v in delta):
        raise ValueError('uniform widths and zero total charge required')
    types = Counter(tuple(history[t][i] for t, _ in delta) for i in range(width))
    queries = 0
    for left, right in combinations_with_replacement(types, 2):
        residual = Counter()
        for a, b, (_, coefficient) in zip(left, right, delta):
            residual[a, b] += coefficient
        if any(residual.values()):
            raise ValueError('nonzero coordinate-type pair marginal')
        queries += 1
    return {'physical_coordinates': width, 'distinct_coordinate_types': len(types),
            'coordinate_signature_entries': width*len(delta),
            'type_pair_histogram_queries': queries,
            'signed_histogram_updates': queries*len(delta),
            'exact_zero_residuals': True}


def verify_seed():
    history = initial_history(BASE_WIDTH)
    orbit = canonical_cycle(BASE_WIDTH)
    # The history never wraps: its last phase is 450 < 466.
    if len(orbit) != 466 or history != orbit[15:451]:
        raise AssertionError('unexpected base canonical history')
    if len(set(history)) != HORIZON+1 or any(x[-1] != 0 for x in history[1:]):
        raise AssertionError('base block is not independent throughout the certified interval')
    cube = []
    for bits, t in zip(product((0, 1), repeat=3), CUBE_TIMES):
        state = sum((CUBE_BLOCKS[i][bit] for i, bit in enumerate(bits)), ())
        sign = (-1)**sum(bits)
        if history[t] != state or dict(INTEGER_DELTA)[t] != sign:
            raise AssertionError('cube state or parity sign mismatch')
        cube.append({'bits': bits, 'time_after_ones': t, 'state': state, 'sign': sign})
    result = {'base_period': len(orbit), 'independent_sweeps': HORIZON,
              'cube': cube, 'profiles': {}}
    for name, delta, denominator in [('integer', INTEGER_DELTA, 1),
                                      ('bounded', BOUNDED_DELTA, BOUNDED_DENOMINATOR),
                                      ('bounded_integer_totals', INTEGER_TOTAL_DELTA,
                                       INTEGER_TOTAL_DENOMINATOR)]:
        profile = cumulative_profile(delta, denominator)
        checks = verify_pair_trade(history, delta)
        if profile['minimum_weight'] < 0 or profile['mass_removed'] <= 0:
            raise AssertionError('profile is not a feasible undercount')
        result['profiles'][name] = {**profile, **checks}
    if result['profiles']['integer']['mass_removed'] != 36:
        raise AssertionError('incorrect integer decrement')
    bounded = result['profiles']['bounded']
    if bounded['maximum_weight'] > 1 or bounded['mass_removed'] != Fraction(91544, 287):
        raise AssertionError('incorrect bounded fractional certificate')
    integral = result['profiles']['bounded_integer_totals']
    if (integral['maximum_weight'] > 1 or integral['minimum_weight'] <= 0
            or integral['mass_removed'] != 316):
        raise AssertionError('incorrect rescaled integer-total certificate')
    return result


def lift_state(base_state, width, time_after_ones):
    """Block formula, valid only in the separately certified time window."""
    q, r = divmod(width, BASE_WIDTH)
    if q < 1 or r not in (0, 1, 2) or not 0 <= time_after_ones <= HORIZON:
        raise ValueError('width 16q+r, q>=1, r in {0,1,2}, and certified time required')
    tail = () if r == 0 else ((1,) if r == 1 else
                            ((1, 1) if time_after_ones % 2 == 0 else (2, 0)))
    return tuple(base_state)*q+tail


def occupation_numerators(orbit, delta, denominator):
    """Weights on a supplied canonical cycle; construction is not free."""
    width = len(orbit[0])
    if orbit[0] != (width,)+(0,)*(width-1) or len(set(orbit)) != len(orbit):
        raise ValueError('a distinct root-started canonical cycle is required')
    if any(sweep(x) != orbit[(i+1) % len(orbit)] for i, x in enumerate(orbit)):
        raise ValueError('supplied cycle has an incorrect physical edge')
    profile = cumulative_profile(delta, denominator)
    weights = [denominator]*len(orbit)
    for t, removal in enumerate(profile['removal_numerators']):
        if removal:
            phase = width-1+t
            if phase >= len(orbit):
                raise ValueError('perturbation wraps or leaves the supplied orbit')
            weights[phase] -= removal
    if weights[0] != denominator or min(weights) < 0:
        raise ValueError('root normalization or nonnegativity failed')
    return weights


def direct_stationarity(orbit, weights):
    """Independently sum every weighted edge's unary/pair changes."""
    if len(weights) != len(orbit) or any(type(w) is not int or w < 0 for w in weights):
        raise ValueError('one nonnegative integer numerator per state required')
    width, residual, updates = len(orbit[0]), Counter(), 0
    windows = [(i,) for i in range(width)]+list(combinations(range(width), 2))
    for t, weight in enumerate(weights):
        before, after = orbit[t], orbit[(t+1) % len(orbit)]
        for window in windows:
            left = tuple(before[i] for i in window)
            right = tuple(after[i] for i in window)
            residual[window, right] += weight
            residual[window, left] -= weight
            updates += 2
    if any(residual.values()):
        raise ValueError('weighted occupation is not pair-stationary')
    return {'weighted_histogram_updates': updates, 'feature_bins': len(residual),
            'exact_zero_residuals': True}

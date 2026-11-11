"""An exact interaction-order obstruction for robust canonical scores.

The cube labels follow from the alternating-sector proof, not from an
orbit constructor. Binomial tails use total, not average, squared error.
The sector automaton demonstrates the scope of the excluded score class.
"""

from fractions import Fraction
from math import comb

from algebraic_membership import Automaton, sum_model


def _cube_dimension(width, fixed_pairs):
    if (type(width) is not int or width % 2 or
            type(fixed_pairs) is not int or fixed_pairs < 1 or
            width <= 2*fixed_pairs):
        raise ValueError('even width and a nonempty fixed and free pair block required')
    return width//2-fixed_pairs


def _bits(bits):
    bits = tuple(bits)
    if not bits or any(type(b) is not int or b not in (0, 1) for b in bits):
        raise ValueError('nonempty tuple of integer bits required')
    return bits


def cube_state(width, bits, fixed_pairs=2):
    """Catalan root-concatenation state with a fixed all-one prefix."""
    dimension = _cube_dimension(width, fixed_pairs)
    bits = _bits(bits)
    if len(bits) != dimension:
        raise ValueError('wrong number of free pair choices')
    return (1, 1)*fixed_pairs + tuple(a for b in bits for a in (1+b, 1-b))


def cube_label(bits):
    """Proved canonical label for a cube with at least one fixed zero bit."""
    return int(not any(_bits(bits)))


def _degree(degree):
    if type(degree) is not int or degree < 0:
        raise ValueError('nonnegative integer interaction order required')
    return degree


def cube_error_floor(dimension, degree):
    """Exact best total squared error for delta_0 at degree <= degree."""
    if type(dimension) is not int or dimension < 1:
        raise ValueError('positive cube dimension required')
    degree = _degree(degree)
    return Fraction(sum(comb(dimension, j) for j in range(degree+1, dimension+1)),
                    1 << dimension)


def interaction_obstruction(width, degree, fixed_pairs=2):
    dimension = _cube_dimension(width, fixed_pairs)
    degree = _degree(degree)
    floor = cube_error_floor(dimension, degree)
    budget = Fraction(1, 16)
    return {'width': width, 'fixed_pairs': fixed_pairs,
            'cube_dimension': dimension, 'interaction_order': degree,
            'cube_states': 1 << dimension, 'canonical_cube_states': 1,
            'squared_error_floor': floor, 'robust_squared_error_budget': budget,
            'excludes_robust_certificate': floor > budget,
            'all_witnesses_erodible': True,
            'all_witnesses_have_known_root_colors': fixed_pairs >= 2,
            'orbit_sweeps': 0, 'binomial_tail_terms': max(0, dimension-degree)}


def minimum_allowed_order(width, fixed_pairs=2):
    """Necessary order from the squared-error bound; never a sufficiency claim."""
    dimension = _cube_dimension(width, fixed_pairs)
    denominator = 1 << dimension
    tail = denominator
    for degree in range(dimension+1):
        tail -= comb(dimension, degree)
        if 16*tail <= denominator:
            return degree
    raise AssertionError('full degree must have zero residual')


def normalized_clock_obstruction(width, degree, fixed_pairs=2):
    """Clock lower bound when the score is invariant and equals one at R.

The strict J<1 certificate fails even at equality in this lower bound.
"""
    dimension = _cube_dimension(width, fixed_pairs)
    degree = _degree(degree)
    characters = sum(comb(dimension, j) for j in range(min(degree, dimension)+1))
    floor = Fraction(1 << dimension, characters)-1
    return {'width': width, 'fixed_pairs': fixed_pairs, 'cube_dimension': dimension,
            'interaction_order': degree, 'available_characters': characters,
            'clock_residual_floor': floor, 'clock_budget_strict': 1,
            'excludes_invariant_score_certificate': floor >= 1,
            'orbit_sweeps': 0}


def projected_cube_score(bits, degree):
    """Orthogonal degree truncation of delta_0, evaluated by Hamming weight."""
    bits = _bits(bits)
    degree = min(_degree(degree), len(bits))
    r, weight = len(bits), sum(bits)
    numerator = 0
    for j in range(degree+1):
        for a in range(max(0, j-(r-weight)), min(j, weight)+1):
            numerator += (-1)**a * comb(weight, a)*comb(r-weight, j-a)
    return Fraction(numerator, 1 << r)


def good_pair(a, b):
    return (a == 0 and b % 2 == 0) or (a % 2 == 1 and b % 2 == 1)


def sector(state):
    """Return aligned=0, staggered=1, or None on nonnegative occupancies."""
    state = tuple(state)
    if any(type(a) is not int or a < 0 for a in state):
        raise ValueError('nonnegative integer occupancies required')
    if not state or len(state) % 2:
        return None
    if all(good_pair(state[i], state[i+1]) for i in range(0, len(state), 2)):
        return 0
    if (state[0] > 0 and state[0] % 2 == 0 and state[-1] == 0 and
            all(good_pair(state[i], state[i+1]) for i in range(1, len(state)-1, 2))):
        return 1
    return None


def _sector_component(staggered):
    # Categories 0,1,2 mean zero, odd, positive even. A zero input bit
    # closes an occupancy; a one increments its category.
    phases = ('first', 'even', 'odd') + (('head',) if staggered else ())
    states = [(phase, category) for phase in phases for category in (0, 1, 2)]
    lookup = {state: i for i, state in enumerate(states)}
    matrices = [[{} for _ in states] for _ in range(2)]
    for i, (phase, category) in enumerate(states):
        matrices[1][i][lookup[phase, 2 if category == 1 else 1]] = 1
        after = None
        if phase == 'head' and category == 2:
            after = 'first'
        elif phase == 'first':
            after = 'even' if category == 0 else 'odd' if category == 1 else None
        elif phase == 'even' and category in (0, 2):
            after = 'first'
        elif phase == 'odd' and category == 1:
            after = 'first'
        if after is not None:
            matrices[0][i][lookup[after, 0]] = 1
    start = 'head' if staggered else 'first'
    end = 'even' if staggered else 'first'
    return Automaton(tuple(tuple(rows) for rows in matrices),
                     {lookup[start, 0]: 1}, {lookup[end, 0]: 1})


def sector_score_model():
    """A uniform 21-state model for S0 union S1 on nonempty Catalan words."""
    return sum_model(_sector_component(False), _sector_component(True))

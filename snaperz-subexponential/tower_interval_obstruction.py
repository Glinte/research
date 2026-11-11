"""Polynomial tower ranking and a base-order-independent interval obstruction.

The interval audit enumerates the complete domain and is a diagnostic,
not a counting algorithm. Ranking, unranking, and individual witnesses do
not enumerate an orbit or a Catalan domain.
"""

from functools import lru_cache
from math import comb

from arithmetic_return_family import exchange, inverse_sweep
from boundary_word_induction import boundary_encode
from interval_order import isometry_pieces
from snaperz import catalan_number, states, sweep


def inject(state):
    return sweep((state[0]+1,)+state[1:])


def tower_encode(base, phase):
    """D((a,z),t)=(a+1-t,J^t(0,z)), including interior phases."""
    base = tuple(base)
    if not base or not 0 <= phase <= base[0]:
        raise ValueError("tower phase must lie between zero and the base head")
    suffix = (0,)+base[1:]
    for _ in range(phase):
        suffix = inject(suffix)
    return (base[0]+1-phase,)+suffix


def tower_decode(state):
    """Recover the unique lower Catalan base and phase in polynomial work."""
    state = tuple(state)
    if len(state) < 2 or state[0] < 1:
        raise ValueError("a Catalan state of width at least two is required")
    suffix, phase = state[1:], 0
    while suffix[0]:
        previous = inverse_sweep(suffix)
        suffix = (previous[0]-1,)+previous[1:]
        if suffix[0] < 0:
            raise ValueError("invalid inverse injection")
        phase += 1
    return (state[0]+phase-1,)+suffix[1:], phase


@lru_cache(None)
def continuations(head, levels):
    """How many successive tower insertions extend a head of this size?"""
    if head < 1 or levels < 0:
        raise ValueError("positive head and nonnegative level count required")
    if levels == 0:
        return 1
    return sum(continuations(following, levels-1)
               for following in range(1, head+2))


def tower_rank(state):
    """Rank by recursively ordered bases, with each phase increasing."""
    state = tuple(state)
    width = len(state)
    if width < 1 or any(a < 0 for a in state) or sum(state) != width:
        raise ValueError("a nonempty Catalan state is required")
    if any(sum(state[:i]) < i for i in range(1, width+1)):
        raise ValueError("invalid Catalan prefix")
    phases = []
    while len(state) > 1:
        state, phase = tower_decode(state)
        phases.append(phase)
    assert state == (1,)
    rank, head = 0, 1
    for level, phase in enumerate(reversed(phases), 2):
        for earlier in range(phase):
            rank += continuations(head+1-earlier, width-level)
        head += 1-phase
    return rank


def tower_unrank(width, rank):
    if width < 1 or not 0 <= rank < catalan_number(width):
        raise ValueError("rank is outside the requested Catalan domain")
    state = (1,)
    for level in range(2, width+1):
        for phase in range(state[0]+1):
            size = continuations(state[0]+1-phase, width-level)
            if rank < size:
                state = tower_encode(state, phase)
                break
            rank -= size
        else:
            raise AssertionError("tower completion counts do not partition ranks")
    return state


def phases(state, orders):
    result = tuple(range(state[0]+1)) if orders is None else tuple(orders[state])
    if sorted(result) != list(range(state[0]+1)):
        raise ValueError("a local order must permute every tower phase")
    return result


def two_level_order(bases, inner_orders=None, outer_orders=None):
    """Arbitrary base order AND arbitrary phase orders at both levels."""
    output = []
    for base in bases:
        for inner in phases(base, inner_orders):
            middle = tower_encode(base, inner)
            for outer in phases(middle, outer_orders):
                output.append(tower_encode(middle, outer))
    return output


def return_step(state):
    result = exchange(state)
    return (result[0],)+sweep(result[1:])


def break_witness(base):
    """A forced adjacent-input/nonadjacent-output pair, in every base order."""
    if base[0] < 2:
        raise ValueError("the witness requires a base head at least two")
    middle = boundary_encode(base, 0)
    before_top = tower_encode(middle, middle[0]-1)
    top = tower_encode(middle, middle[0])
    following_middle = sweep(middle)  # the next inner phase in every order
    following_column = boundary_encode(following_middle, 0)
    returned = return_step(middle)
    image_top = boundary_encode(returned, 0)
    assert sweep(before_top) == top and sweep(top) == image_top
    assert returned[0] == 1 and following_middle[0] >= 2
    assert image_top != before_top and image_top != following_column
    return {"base": base, "adjacent_inputs": (before_top, top),
            "images": (top, image_top), "next_column_start": following_column}


def lower_bound(width):
    """Slightly stronger small-width bound for increasing local phases."""
    if width < 4:
        raise ValueError("the two-level obstruction starts at width four")
    witnesses = catalan_number(width-2)-catalan_number(width-3)
    return {"width": width, "forced_cuts": witnesses,
            "minimum_isometry_pieces": witnesses+1,
            "minimum_two_generator_piece_sum": witnesses+2}


def arbitrary_order_bound(width):
    """Bound valid even with independently permuted phases in EVERY column."""
    if width < 6:
        raise ValueError("the arbitrary-phase-order bound starts at width six")
    cuts = catalan_number(width-1)-4*catalan_number(width-2)+3*catalan_number(width-3)
    return {"width": width, "forced_cuts": cuts,
            "minimum_isometry_pieces": cuts+1,
            "minimum_two_generator_piece_sum": cuts+2}


def affine_order_bound(width):
    """Direct piecewise affine charts also require exponentially many pieces."""
    if width < 8:
        raise ValueError("the arbitrary-slope affine bound starts at width eight")
    remaining = width-8
    cuts = 8*comb(2*remaining+8, remaining)//(2*remaining+8)
    return {"width": width, "forced_cuts": cuts, "minimum_affine_pieces": cuts+1}


def affine_pieces(permutation):
    """Minimum disjoint contiguous pieces with any constant integer slope."""
    pieces, start, size = 0, 0, len(permutation)
    while start < size:
        pieces += 1
        end = min(start+2, size)
        if end < size:
            slope = permutation[start+1]-permutation[start]
            while end < size and permutation[end]-permutation[end-1] == slope:
                end += 1
        start = end
    return pieces


def arbitrary_order_witnesses(base, inner_orders=None, outer_orders=None):
    """Produce at least max(head(base)-3,0) cuts without a global rank table."""
    order = phases(base, inner_orders)
    middle_states = [tower_encode(base, u) for u in order]
    group = set(middle_states)
    outputs_inside = 0
    witnesses = []
    for position, (u, middle) in enumerate(zip(order, middle_states)):
        if u == 0:
            continue
        target = return_step(middle)
        if target in group:
            outputs_inside += 1
            continue
        if position in (0, len(order)-1):
            continue
        # This column is strictly inside its base group; the returned base
        # is outside that group. Its image cannot adjoin ANY rank in this
        # column, regardless of all other local and global order choices.
        outer = phases(middle, outer_orders)
        top_position = outer.index(middle[0])
        left = top_position-1 if top_position else 0
        inputs = tuple(tower_encode(middle, t) for t in outer[left:left+2])
        witnesses.append({"base": base, "inner_phase": u,
                          "middle": middle, "outer_order": outer,
                          "adjacent_inputs": inputs,
                          "images": tuple(sweep(x) for x in inputs)})
    assert outputs_inside <= 1
    assert len(witnesses) >= max(base[0]-3, 0)
    return witnesses


def audit_order(bases, inner_orders=None, outer_orders=None):
    domain = two_level_order(bases, inner_orders, outer_orders)
    index = {state: i for i, state in enumerate(domain)}
    assert len(index) == catalan_number(len(domain[0]))
    permutation = [index[sweep(state)] for state in domain]
    witnessed, affine_columns = [], 0
    for base in bases:
        for witness in arbitrary_order_witnesses(base, inner_orders, outer_orders):
            left, right = (index[state] for state in witness["adjacent_inputs"])
            assert right == left+1
            assert abs(permutation[right]-permutation[left]) != 1
            witnessed.append(left)
            if witness["middle"][0] >= 3:
                column = [index[tower_encode(witness["middle"], t)]
                          for t in witness["outer_order"]]
                images = [permutation[i] for i in column]
                assert affine_pieces(images) >= 2
                affine_columns += 1
    assert len(set(witnessed)) == len(witnessed)
    if len(domain[0]) >= 6:
        assert len(witnessed) >= arbitrary_order_bound(len(domain[0]))["forced_cuts"]
    if len(domain[0]) >= 8:
        assert affine_columns >= affine_order_bound(len(domain[0]))["forced_cuts"]
    return {"width": len(domain[0]), "states_enumerated": len(domain),
            "forced_cuts_checked": len(witnessed),
            "actual_isometry_pieces": isometry_pieces(permutation),
            "nonaffine_columns_checked": affine_columns,
            "actual_affine_pieces": affine_pieces(permutation)}

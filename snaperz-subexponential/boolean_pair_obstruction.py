"""Exact Boolean counterexamples to pair-marginal occupation counting.

The verifier uses only integer arithmetic and literal sweeps. It constructs
finite certificates, not a fast canonical membership oracle. See
boolean-pair-obstruction.md for the all-width argument and domain limits.
"""

from collections import Counter
from itertools import combinations, product

from eroding_prefix import ErasureClassifier
from pair_marginal_obstruction import canonical_cycle, initial_history
from sixteen_section import is_catalan
from snaperz import sweep


BLOCKS_14 = (
    ((1, 1, 1, 3, 0, 2, 0, 0), (4, 0, 0, 0, 4, 0, 0, 0)),
    ((1, 1, 1, 1), (4, 0, 0, 0)),
    ((1, 1), (2, 0)),
)
BLOCKS_16 = (
    ((1, 3), (3, 1)),
    ((0, 0, 1, 3), (1, 1, 0, 2)),
    ((0, 0, 1, 3, 1, 3, 0, 0, 0, 0),
     (0, 0, 1, 5, 1, 1, 0, 0, 0, 0)),
)
BLOCKS_14_PARITY = (
    ((1, 1, 1, 1, 3, 1, 0, 0, 1, 1), (4, 1, 1, 1, 1, 1, 1, 0, 0, 0)),
    ((1, 1), (2, 0)),
    ((1, 1), (2, 0)),
)
PARITY_CYCLE_START = (1, 1, 1, 1, 3, 0, 1, 0, 3, 1, 0, 0, 1, 1)
# Binary indices of start/end cube vertices, and number of included states.
ADDED_ARCS_14 = ((3, 4, 63), (5, 2, 3), (6, 1, 97))
ADDED_ARCS_16 = ((3, 2, 24), (5, 4, 66))
ADDED_ARCS_14_PARITY = ((1, 5, 15), (2, 6, 15), (4, 3, 17))
REMOVED_INTERVALS_16 = ((66, 76), (108, 366))  # half-open, from all ones


def cube_vertices(blocks):
    vertices = tuple(sum(parts, ()) for parts in product(*blocks))
    if len(vertices) != 8 or len(set(vertices)) != 8:
        raise ValueError('eight distinct three-block cube vertices required')
    if not all(is_catalan(x) for x in vertices):
        raise ValueError('cube vertex outside the Catalan domain')
    return vertices


def trace_arc(start, end, length):
    """Replay exactly length sweeps; return the half-open state arc."""
    if type(length) is not int or length < 1:
        raise ValueError('positive integer arc length required')
    arc, current = [], tuple(start)
    for _ in range(length):
        if not is_catalan(current):
            raise ValueError('arc left the Catalan domain')
        arc.append(current)
        current = sweep(current)
    if current != tuple(end) or len(set(arc)) != length:
        raise ValueError('incorrect endpoint or repeated arc state')
    return arc


def state_boundary(removed, added):
    """Exact signed full-state divergence of the occupation modification."""
    boundary = Counter()
    for states, coefficient in ((removed, -1), (added, 1)):
        for x in states:
            boundary[sweep(x)] += coefficient
            boundary[x] -= coefficient
    return {x: value for x, value in boundary.items() if value}


def verify_marginal_charge(charge, maximum_order=2):
    """Check every coordinate marginal through the requested order."""
    if not charge or sum(charge.values()):
        raise ValueError('nonempty zero-total signed charge required')
    n = len(next(iter(charge)))
    if any(len(x) != n for x in charge):
        raise ValueError('mixed state widths')
    queries = 0
    for order in range(1, maximum_order+1):
        for coordinates in combinations(range(n), order):
            residual = Counter()
            for x, coefficient in charge.items():
                residual[tuple(x[i] for i in coordinates)] += coefficient
            if any(residual.values()):
                raise ValueError('nonzero coordinate marginal: '+str(coordinates))
            queries += 1
    return queries


def verify_boolean_subset(subset):
    """Directly compare input/output pair histograms, with unit weights."""
    subset = list(subset)
    if not subset or len(set(subset)) != len(subset):
        raise ValueError('nonempty set of distinct states required')
    n = len(subset[0])
    if (n,)+(0,)*(n-1) not in subset:
        raise ValueError('root missing')
    if any(len(x) != n or not is_catalan(x) for x in subset):
        raise ValueError('invalid state')
    outputs = [sweep(x) for x in subset]
    queries = 0
    for coordinates in [(i,) for i in range(n)]+list(combinations(range(n), 2)):
        before = Counter(tuple(x[i] for i in coordinates) for x in subset)
        after = Counter(tuple(x[i] for i in coordinates) for x in outputs)
        if before != after:
            raise ValueError('nonstationary Boolean subset')
        queries += 1
    return {'states': len(subset), 'terminal_states': sum(x[-1] for x in subset),
            'marginals_checked': queries}


def verify_cube_boundary(vertices, removed, added, sign=-1):
    expected = {x: sign*(-1)**i.bit_count() for i, x in enumerate(vertices)}
    actual = state_boundary(removed, added)
    if actual != expected:
        raise ValueError('arc boundary is not the signed cube')
    return verify_marginal_charge(actual)


def finite_erodible_certificate():
    """A 196-state Boolean set in E_14, while the canonical period is 198."""
    vertices = cube_vertices(BLOCKS_14)
    orbit = canonical_cycle(14)
    removed = trace_arc(vertices[7], vertices[0], 165)
    if len(orbit) != 198 or removed != orbit[16:181]:
        raise ValueError('incorrect canonical arc')
    arcs = [trace_arc(vertices[a], vertices[b], length)
            for a, b, length in ADDED_ARCS_14]
    added = sum(arcs, [])
    if set(added) & set(orbit) or len(set(added)) != 163:
        raise ValueError('added arcs overlap each other or the canonical orbit')
    verify_cube_boundary(vertices, removed, added)
    subset = (set(orbit)-set(removed)) | set(added)
    result = verify_boolean_subset(subset)
    classifier = ErasureClassifier()
    if any(classifier.classify(x)[0] for x in subset):
        raise ValueError('certificate contains a nonerodible state')
    result.update({'width': 14, 'true_period': len(orbit), 'true_terminal_states':
                   sum(x[-1] for x in orbit), 'removed': len(removed),
                   'added': len(added), 'canonical_states_retained': 33,
                   'all_states_erodible': True,
                   'erasure_verification_work': classifier.statistics()})
    return result


def finite_erodible_parity_certificate():
    """A 126-state erodible Boolean set with the correct terminal parity."""
    vertices = cube_vertices(BLOCKS_14_PARITY)
    orbit = canonical_cycle(14)
    removed = trace_arc(vertices[0], vertices[7], 145)
    if len(orbit) != 198 or removed != orbit[27:172]:
        raise ValueError('incorrect canonical arc')
    arcs = [trace_arc(vertices[a], vertices[b], length)
            for a, b, length in ADDED_ARCS_14_PARITY]
    added = sum(arcs, [])
    if set(added) & set(orbit) or len(set(added)) != 47:
        raise ValueError('added arcs overlap each other or the canonical orbit')
    verify_cube_boundary(vertices, removed, added, sign=1)
    subset = (set(orbit)-set(removed)) | set(added)
    raw = verify_boolean_subset(subset)
    cycle = trace_arc(PARITY_CYCLE_START, PARITY_CYCLE_START, 26)
    if set(cycle) & (subset | set(orbit)) or sum(x[-1] for x in cycle) != 3:
        raise ValueError('parity-correcting cycle is not disjoint or has wrong count')
    subset |= set(cycle)
    result = verify_boolean_subset(subset)
    classifier = ErasureClassifier()
    if any(classifier.classify(x)[0] for x in subset):
        raise ValueError('certificate contains a nonerodible state')
    true_terminal = sum(x[-1] for x in orbit)
    if result['terminal_states'] % 2 != true_terminal % 2:
        raise ValueError('terminal parity changed')
    result.update({'width': 14, 'true_period': len(orbit),
                   'true_terminal_states': true_terminal, 'true_epsilon': true_terminal % 2,
                   'false_epsilon': result['terminal_states'] % 2,
                   'removed': len(removed), 'added_arc_states': len(added),
                   'added_cycle_states': len(cycle), 'added_cycle_terminal_states': 3,
                   'raw_count': raw['states'], 'raw_terminal_states': raw['terminal_states'],
                   'canonical_states_retained': 53, 'all_states_erodible': True,
                   'erasure_verification_work': classifier.statistics()})
    return result


def base_changes():
    vertices = cube_vertices(BLOCKS_16)
    history = initial_history(16)
    removed = [history[t] for lo, hi in REMOVED_INTERVALS_16 for t in range(lo, hi)]
    arcs = [trace_arc(vertices[a], vertices[b], length)
            for a, b, length in ADDED_ARCS_16]
    return vertices, history, removed, arcs


def verify_base():
    vertices, history, removed, arcs = base_changes()
    orbit = canonical_cycle(16)
    if len(orbit) != 466 or history != orbit[15:451]:
        raise ValueError('incorrect canonical block history')
    if any(x[-1] for x in history[1:]) or len(set(history)) != 436:
        raise ValueError('block independence interval failed')
    added = sum(arcs, [])
    if len(set(added)) != 90 or set(added) & set(orbit):
        raise ValueError('added arcs are not disjoint noncanonical states')
    verify_cube_boundary(vertices, removed, added)
    periods = []
    for (a, _, _), period in zip(ADDED_ARCS_16, (28, 328)):
        cycle = trace_arc(vertices[a], vertices[a], period)
        if any(x[-1] for x in cycle):
            raise ValueError('auxiliary cycle emits a terminal one')
        periods.append(period)
    subset = (set(orbit)-set(removed)) | set(added)
    result = verify_boolean_subset(subset)
    result.update({'width': 16, 'true_period': 466, 'true_terminal_states': 2,
                   'removed': len(removed), 'added': len(added),
                   'auxiliary_cycle_periods': periods,
                   'auxiliary_erasure_core': 16, 'independent_sweeps': 435})
    return result


def lift_block(state, width, time):
    if type(width) is not int:
        raise ValueError('integer width required')
    q, r = divmod(width, 16)
    if q < 1 or r not in (0, 1, 2) or len(state) != 16:
        raise ValueError('width 16q+r, q>=1, r in {0,1,2}, required')
    tail = () if r == 0 else (1,) if r == 1 else (1, 1) if time % 2 == 0 else (2, 0)
    return tuple(state)*q+tail


def lift_changes(width):
    """Finite arc modification and pair checks, without the full root orbit."""
    vertices, history, _, arcs = base_changes()
    removed = [lift_block(history[t], width, t)
               for lo, hi in REMOVED_INTERVALS_16 for t in range(lo, hi)]
    added = [lift_block(x, width, t) for arc in arcs for t, x in enumerate(arc)]
    if len(set(removed)) != 268 or len(set(added)) != 90 or set(removed) & set(added):
        raise ValueError('lifted arcs overlap')
    lifted_vertices = tuple(lift_block(x, width, 0) for x in vertices)
    verify_cube_boundary(lifted_vertices, removed, added)
    return removed, added


def verify_lift(width):
    removed, added = lift_changes(width)
    # Independently replay the physical canonical history; check actual gates
    # on every added state through state_boundary, not just the product formula.
    history = initial_history(width)
    expected = [history[t] for lo, hi in REMOVED_INTERVALS_16 for t in range(lo, hi)]
    if removed != expected:
        raise ValueError('removed states are not on the canonical history')
    return {'width': width, 'removed': len(removed), 'added': len(added),
            'count_deficit': len(removed)-len(added),
            'terminal_deficit': sum(x[-1] for x in removed)-sum(x[-1] for x in added),
            'marginals_checked': width*(width+1)//2,
            'canonical_history_sweeps': 435,
            'modification_edge_sweeps': len(removed)+len(added)}

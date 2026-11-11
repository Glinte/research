"""Compile whole first-core-return intervals at binary mass.

Two bounded source coordinates and a residue modulo forty leave one
integer parameter. The native first-H partition and exact controller
laps produce affine endpoints and affine clock weights at fixed mass.
"""

from dataclasses import dataclass
from functools import lru_cache

from eight_prefix_four_controller import CUTS, FIELDS, checked_point, compiled_rules, compose, in_bulk, in_core, physical, route
from eight_prefix_four_native import compiled_returns
from polynomial_interval_orbits import add as poly_add, evaluate
from six_interval_counter import add, match, restrict, value


MODULUS = 40
BOUND = 16
CHART_BOUND = (sum(CUTS)-1)*3*BOUND*MODULUS


def address(point):
    point = checked_point(point)
    if in_bulk(point) or not in_core(point, BOUND):
        raise ValueError('a non-bulk core point is required')
    defect = next(i for i, x in enumerate(point) if x < CUTS[i])
    other = next(i for i, x in enumerate(point) if i != defect and x < BOUND)
    free = [i for i in range(4) if i not in (defect, other)]
    return (defect, point[defect], other, point[other], point[free[0]] % MODULUS), point[free[0]]//MODULUS


def chart(suffix_mass, key):
    if type(suffix_mass) is not int or suffix_mass < 1 or len(key) != 5 or any(type(x) is not int for x in key):
        raise ValueError('positive integer suffix mass and a five-integer chart key required')
    defect, small, other, second, residue = key
    if (defect not in range(4) or other not in range(4) or defect == other
            or not 0 <= small < CUTS[defect] or not 0 <= second < BOUND
            or not 0 <= residue < MODULUS or (defect == 0 and small == 0)):
        raise ValueError('invalid core chart key')
    free = [i for i in range(4) if i not in (defect, other)]
    remaining = suffix_mass-small-second
    point = [(0, 0)]*4
    point[defect], point[other] = (0, small), (0, second)
    point[free[0]], point[free[1]] = (MODULUS, residue), (-MODULUS, remaining-residue)
    domain = (0, (remaining-residue)//MODULUS)
    if domain[0] > domain[1]:
        return domain, tuple(point)
    tests = [(point[0], 1, None)]
    tests.extend((point[i], CUTS[i], None) for i in range(defect))
    tests.extend((point[i], BOUND, None) for i in range(other) if i != defect)
    domain, _ = match(domain, tests)
    return ((0, -1) if domain is None else domain), tuple(point)


def linear(coefficients, point):
    slope = sum(c*x[0] for c, x in zip(coefficients[:-1], point))
    offset = coefficients[-1]+sum(c*x[1] for c, x in zip(coefficients[:-1], point))
    return (offset, slope)


def rule_image(point, rule):
    endpoint = tuple(add(point[i] if i >= 0 else (0, 0), (0, offset)) for i, offset in rule.endpoint)
    return endpoint, (linear(rule.clock, point), (rule.visits,), (4,), (1,))


def add_weights(first, second):
    return tuple(poly_add(x, y) for x, y in zip(first, second))


@dataclass(frozen=True)
class Program:
    phases: tuple
    drift: tuple
    guard: tuple
    clock: tuple
    visits: int


@lru_cache(maxsize=None)
def program(mode):
    rules, _ = compiled_rules(BOUND)
    prefix, phases, drift = route(mode, BOUND)
    if prefix or len(phases) > 12:
        raise AssertionError('controller is not covered by the certified cyclic routes')
    state = tuple((i, 0) for i in range(4))
    guard, clock, visits = [0]*4, [0]*5, 0
    for phase in phases:
        rule = rules[phase]
        for i, coefficient in enumerate(rule.clock[:-1]):
            origin, offset = state[i]
            clock[-1] += coefficient*offset
            if origin >= 0:
                clock[origin] += coefficient
        clock[-1] += rule.clock[-1]
        visits += rule.visits
        state = compose(state, rule.endpoint)
        for i, (origin, offset) in enumerate(state):
            if i == rule.target[0]:
                continue
            if origin < 0:
                raise AssertionError('large controller coordinate became constant')
            guard[origin] = max(guard[origin], BOUND-offset)
    if any(drift) and (sum(delta < 0 for delta in drift) != 1
                       or any(MODULUS % abs(delta) for delta in drift if delta)):
        raise AssertionError('chart modulus does not support a controller drift')
    if any(drift) and len({clock[i] for i in range(4) if i != mode[0]}) != 1:
        raise AssertionError('drifting lap clock is not constant at fixed mass and control mode')
    return Program(phases, drift, tuple(guard), tuple(clock), visits)


@dataclass(frozen=True)
class SectionPiece:
    domain: tuple
    endpoint: tuple
    weights: tuple

    def apply(self, parameter):
        if type(parameter) is not int or not self.domain[0] <= parameter <= self.domain[1]:
            raise ValueError('parameter outside the first-core-return interval')
        counts = tuple(evaluate(p, parameter) for p in self.weights)
        if any(type(x) is not int for x in counts):
            raise AssertionError('nonintegral first-core return weight')
        return dict(event='return', endpoint=physical(tuple(value(x, parameter) for x in self.endpoint)),
                    **dict(zip(FIELDS, map(int, counts))))


def prefix_exit(domain, point, weights, phases):
    rules, _ = compiled_rules(BOUND)
    for mode in phases:
        rule = rules[mode]
        point, increment = rule_image(point, rule)
        weights = add_weights(weights, increment)
        inside, outside = match(domain, tuple((x, BOUND, None) for i, x in enumerate(point) if i != rule.target[0]))
        for part in outside:
            yield SectionPiece(part, point, weights)
        if inside is None:
            return
        domain = inside
    raise AssertionError('failed lap guard did not yield a first-core exit')


def controller_exit(domain, point, weights, mode):
    plan = program(mode)
    whole, partial = match(domain, tuple((x, low, None) for x, low in zip(point, plan.guard) if low))
    for part in partial:
        yield from prefix_exit(part, point, weights, plan.phases)
    if whole is None:
        return
    if not any(plan.drift):
        raise AssertionError('a core source entered a closed core-free cycle')
    decreasing = next(i for i, delta in enumerate(plan.drift) if delta < 0)
    divisor = -plan.drift[decreasing]
    slope, offset = point[decreasing]
    if slope % divisor:
        raise AssertionError('nonconstant division residue within a source chart')
    repeats = slope//divisor, 1+(offset-plan.guard[decreasing])//divisor
    repetition_poly = (repeats[1], repeats[0])
    clock_slope = sum(c*delta for c, delta in zip(plan.clock[:-1], plan.drift))
    base_clock, parameter_slope = linear(plan.clock, point)
    if clock_slope or parameter_slope:
        raise AssertionError('drifting lap clock varies at fixed mass and control mode')
    clock = tuple(base_clock*x for x in repetition_poly)
    increment = (clock, tuple(plan.visits*x for x in repetition_poly),
                 tuple(4*len(plan.phases)*x for x in repetition_poly),
                 tuple(len(plan.phases)*x for x in repetition_poly))
    weights = add_weights(weights, increment)
    point = tuple(add(x, (repeats[0]*delta, repeats[1]*delta)) for x, delta in zip(point, plan.drift))
    inside, outside = match(whole, tuple((x, BOUND, None) for i, x in enumerate(point) if i != mode[0]))
    if outside or inside != whole:
        raise AssertionError('safe complete laps reached the core too early')
    yield from prefix_exit(whole, point, weights, plan.phases)


def small_parts(domain, point):
    pending = [(domain, 0, ())]
    while pending:
        region, i, small = pending.pop()
        if i == 4:
            yield region, small
            continue
        for low, high in ((0, BOUND-1), (BOUND, None)):
            part = restrict(region, point[i], low, high)
            if part is not None:
                pending.append((part, i+1, small+(i,) if low == 0 else small))


@lru_cache(maxsize=None)
def native_sources(defect, small, other, second):
    """Select fixed-coordinate boxes once for all residues and masses."""
    return tuple(piece for piece in compiled_returns()[0]
                 if all(piece.box[i][0] <= fixed and (piece.box[i][1] is None or fixed <= piece.box[i][1])
                        for i, fixed in ((defect, small), (other, second))))


def compile_chart(suffix_mass, key):
    domain, source = chart(suffix_mass, key)
    if domain[0] > domain[1]:
        return ()
    results = []
    for native in native_sources(*key[:4]):
        region, _ = match(domain, tuple((x, low, high) for x, (low, high) in zip(source, native.box)))
        if region is None:
            continue
        point, weights = rule_image(source, native)
        for part, small in small_parts(region, point):
            if len(small) >= 2:
                results.append(SectionPiece(part, point, weights))
                continue
            if len(small) != 1:
                raise AssertionError('a core return entered the invariant interior')
            index = small[0]
            if point[index][0]:
                if part[1] != part[0]:
                    raise AssertionError('a small varying coordinate spans multiple residue points')
                parts = [(t, t) for t in range(part[0], part[1]+1)]
            else:
                parts = [part]
            for entry in parts:
                fixed = value(point[index], entry[0])
                if not 0 <= fixed < CUTS[index] or (index == 0 and fixed == 0):
                    raise AssertionError('one-small endpoint is not a valid exterior controller mode')
                normalized = (tuple((0, value(x, entry[0])) for x in point)
                              if entry[0] == entry[1] else point)
                results.extend(controller_exit(entry, normalized, weights, (index, fixed)))
    results.sort(key=lambda piece: piece.domain)
    cursor = domain[0]
    for i, piece in enumerate(results):
        if piece.domain[0] != cursor:
            raise AssertionError('first-core source intervals do not form a partition')
        cursor = piece.domain[1]+1
        if piece.domain[0] == piece.domain[1]:
            piece = SectionPiece(piece.domain, tuple((0, value(x, piece.domain[0])) for x in piece.endpoint), piece.weights)
            results[i] = piece
        slopes = [x[0] for x in piece.endpoint]
        if any(slope not in (-MODULUS, 0, MODULUS) for slope in slopes) or sum(slopes):
            raise AssertionError('first-core endpoint does not have isometric chart slopes')
        if not any(slopes) and piece.domain[0] != piece.domain[1]:
            raise AssertionError('first-core return collapsed a nonsingleton interval')
        if max(map(len, piece.weights)) > 2:
            raise AssertionError('first-core weight is not affine at fixed mass')
    if cursor != domain[1]+1:
        raise AssertionError('incomplete first-core source interval coverage')
    return tuple(results)

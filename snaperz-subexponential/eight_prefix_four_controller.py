"""Exact first-core passages for the eight-cell four-one-prefix family.

The closed rotation chamber is counted directly. Outside it, a state
with only one coordinate below 64 has one of 43 finite control modes.
After tracking the permutation of its three large coordinates, a
repeated mode is a translation whose guarded repetitions can be summed.
"""

from collections import Counter
from dataclasses import dataclass
from functools import lru_cache

from five_cell_certificate import equal, match, restrict
from six_return_certificate import sweep_parts, transition
from seven_channel_certificate import clock_add, normalize_clock


CUTS = (10, 16, 16, 2)
BOUND = 64
MODE_BOUND = (sum(CUTS)-1)*6
FIELDS = ('elapsed', 'terminal_visits', 'head_one_returns', 'prefix_returns')
INITIAL = tuple((i, 0) for i in range(7))


def checked_point(point):
    point = tuple(point)
    if len(point) != 4 or any(type(x) is not int or x < 0 for x in point) or point[0] < 1:
        raise ValueError('four nonnegative suffix coordinates with a positive head required')
    return point


def physical(point):
    return (1,)*4+tuple(point)


def in_bulk(point):
    return all(x >= cut for x, cut in zip(point, CUTS))


def in_core(point, bound=BOUND):
    return sum(x < bound for x in point) >= 2


def profile(point, bound=BOUND):
    point = checked_point(point)
    small = [i for i, x in enumerate(point) if x < bound]
    if len(small) != 1 or point[small[0]] >= CUTS[small[0]]:
        raise ValueError('one small coordinate outside the rotation chamber required')
    return small[0], point[small[0]]


def observations(box, tail):
    width = len(tail)
    for head in range(width+2):
        domain = restrict(box, tail[0], head, head if head <= width else None)
        if domain is None:
            continue
        pending = [(domain, ((-1, 1),)+tail, int(head == width+1))]
        explicit = min(head+1, width)
        for step in range(explicit):
            following = []
            for part, state, count in pending:
                yes, no = match(part, ((state[-1], 1, 1),))
                counted = [(p, count) for p in no]+([(yes, count+1)] if yes is not None else [])
                for p, visits in counted:
                    if step+1 == explicit:
                        following.append((p, state, visits))
                    else:
                        following.extend((q, y, visits) for q, y in sweep_parts(p, state))
            pending = following
        for part, _, visits in pending:
            yield part, visits


@dataclass(frozen=True)
class Rule:
    endpoint: tuple
    clock: tuple
    visits: int
    target: tuple | None
    pre_states: int

    def apply(self, point):
        endpoint = tuple((point[i] if i >= 0 else 0)+offset for i, offset in self.endpoint)
        elapsed = self.clock[-1]+sum(c*x for c, x in zip(self.clock[:-1], point))
        return dict(endpoint=physical(endpoint), elapsed=elapsed, terminal_visits=self.visits,
                    head_one_returns=4, prefix_returns=1)


def compile_rule(suffix_box, *, bulk=False):
    initial = ((1, 1),)*3+suffix_box
    pending, pre_states = [(initial, INITIAL, (0,)*8, 0)], 0
    for depth in range(4):
        following = []
        for box, state, clock, visits in pending:
            if depth and match(box, tuple((state[i], 1, 1) for i in range(3)))[0] is not None:
                raise AssertionError('premature H return in controller rule')
            pre_states += 1
            for part, added in observations(box, state):
                for domain, endpoint in transition(part, state):
                    following.append((domain, endpoint, clock_add(clock, state[0]), visits+added))
        pending = following
    if len(pending) != 1 or pending[0][0] != initial:
        raise AssertionError('controller source is not one unbounded affine piece')
    box, state, clock, visits = pending[0]
    if not all(equal(value, (-1, 1), box) for value in state[:3]):
        raise AssertionError('controller endpoint left H')
    endpoint = []
    for i, offset in state[3:]:
        if i >= 0 and box[i][0] == box[i][1]:
            i, offset = -1, box[i][0]+offset
        endpoint.append((i-3 if i >= 0 else -1, offset))
    clock = normalize_clock(clock, box)[3:]
    target = None
    if not bulk:
        small = [(i, offset) for i, (source, offset) in enumerate(endpoint)
                 if source < 0 and offset < CUTS[i]]
        free = [i for i, (low, high) in enumerate(suffix_box) if low != high]
        if len(small) != 1 or sorted(i for i, _ in endpoint if i >= 0) != free:
            raise AssertionError('controller does not transport one fixed defect and the free coordinates')
        target = small[0]
    return Rule(tuple(endpoint), clock, visits, target, pre_states)


@lru_cache(maxsize=None)
def compiled_rules(bound=BOUND):
    if type(bound) is not int or bound < max(CUTS):
        raise ValueError('integer core threshold at least 16 required')
    rules = {}
    for small, cut in enumerate(CUTS):
        for fixed in range(cut):
            if (small, fixed) == (0, 0):
                continue
            box = tuple((fixed, fixed) if i == small else (bound, None) for i in range(4))
            rules[small, fixed] = compile_rule(box)
    if sorted(rule.target for rule in rules.values()) != sorted(rules):
        raise AssertionError('controller target modes are not a permutation')
    bulk = compile_rule(tuple((cut, None) for cut in CUTS), bulk=True)
    if (bulk.endpoint != ((1, -6), (2, 0), (3, 14), (0, -8))
            or bulk.clock != (1, 0, 0, 0, 7) or bulk.visits != 1):
        raise AssertionError('false eight-cell bulk rotation')
    return rules, bulk


def compose(expressions, endpoint):
    return tuple((-1, offset) if i < 0 else (expressions[i][0], expressions[i][1]+offset)
                 for i, offset in endpoint)


@lru_cache(maxsize=None)
def route(source, bound=BOUND):
    rules, _ = compiled_rules(bound)
    if source not in rules:
        raise ValueError('unknown controller profile')
    small, fixed = source
    state = tuple((-1, fixed) if i == small else (i, 0) for i in range(4))
    mode, seen, steps = source, {}, []
    while (mode, tuple(i for i, _ in state)) not in seen:
        if len(steps) >= MODE_BOUND:
            raise AssertionError('lifted controller bound exceeded')
        seen[mode, tuple(i for i, _ in state)] = len(steps)
        steps.append((mode, state))
        rule = rules[mode]
        state, mode = compose(state, rule.endpoint), rule.target
    start = seen[mode, tuple(i for i, _ in state)]
    entry = steps[start][1]
    drift = tuple(end[1]-begin[1] for begin, end in zip(entry, state))
    if sum(drift) or drift[mode[0]]:
        raise AssertionError('controller drift does not preserve mass or its small value')
    return tuple(key for key, _ in steps[:start]), tuple(key for key, _ in steps[start:]), drift


def count_until_core(a, b, c, d, work=None, *, bound=BOUND):
    point = source = checked_point((a, b, c, d))
    work = Counter() if work is None else work
    rules, _ = compiled_rules(bound)
    totals = dict.fromkeys(FIELDS, 0)
    def result(event):
        return dict(event=event, endpoint=physical(point), **totals)
    def step(mode):
        nonlocal point
        if profile(point, bound) != mode:
            raise AssertionError('controller mode disagrees with its concrete point')
        answer = rules[mode].apply(point)
        point = answer['endpoint'][4:]
        for field in FIELDS:
            totals[field] += answer[field]
        work['explicit_controller_steps'] += 1
    if in_bulk(point):
        word = (a, b-6, c-6, d+8)
        period = next(k for k in (1, 2, 4) if word == word[:k]*(4//k))
        totals.update(elapsed=sum(word[:period])+7*period, terminal_visits=period,
                      head_one_returns=4*period, prefix_returns=period)
        return result('cycle')
    if in_core(point, bound):
        return result('exit')
    prefix, lap, drift = route(profile(point, bound), bound)
    for mode in prefix:
        step(mode)
        if in_core(point, bound):
            return result('exit')
        if point == source:
            return result('cycle')

    entry = point
    expressions = tuple((i, 0) for i in range(4))
    guards = []
    lap_clock = [0]*5
    lap_visits = 0
    for mode in lap:
        rule = rules[mode]
        for i, coefficient in enumerate(rule.clock[:-1]):
            origin, offset = expressions[i]
            lap_clock[-1] += coefficient*offset
            if origin >= 0:
                lap_clock[origin] += coefficient
        lap_clock[-1] += rule.clock[-1]
        lap_visits += rule.visits
        expressions = compose(expressions, rule.endpoint)
        guards.extend(expression for i, expression in enumerate(expressions) if i != rule.target[0])
    if not any(drift):
        for mode in lap:
            step(mode)
            if in_core(point, bound):
                return result('exit')
            if point == source:
                return result('cycle')
        raise AssertionError('an injective return entered a disjoint zero-drift cycle')

    repeats = None
    for origin, offset in guards:
        if origin < 0:
            raise AssertionError('a large coordinate became constant')
        base, slope = entry[origin]+offset, drift[origin]
        if base < bound:
            repeats = 0
            break
        if slope < 0:
            limit = (base-bound)//(-slope)+1
            repeats = limit if repeats is None else min(repeats, limit)
    if repeats is None:
        raise AssertionError('nonzero mass-preserving drift has no decreasing guard')
    base_clock = lap_clock[-1]+sum(c*x for c, x in zip(lap_clock[:-1], entry))
    clock_slope = sum(c*x for c, x in zip(lap_clock[:-1], drift))
    totals['elapsed'] += repeats*base_clock+clock_slope*repeats*(repeats-1)//2
    totals['terminal_visits'] += repeats*lap_visits
    totals['head_one_returns'] += repeats*4*len(lap)
    totals['prefix_returns'] += repeats*len(lap)
    point = tuple(x+repeats*delta for x, delta in zip(entry, drift))
    work['summed_controller_laps'] += repeats
    work['controller_sum_queries'] += 1
    for mode in lap:
        step(mode)
        if in_core(point, bound):
            return result('exit')
    raise AssertionError('maximal safe lap sum did not reach the core on the next lap')


def first_core_return(a, b, c, d, work=None, *, bound=BOUND):
    """Positive first return on the non-bulk, two-small-coordinate core."""
    from prefix_four_return import first_return
    point = checked_point((a, b, c, d))
    # Validate even when the initial point is already in the core.
    compiled_rules(bound)
    if in_bulk(point) or not in_core(point, bound):
        raise ValueError('a non-bulk core source is required')
    work = Counter() if work is None else work
    edge = first_return(point, work)
    continuation = count_until_core(*edge['reduced'], work, bound=bound)
    if continuation['event'] != 'exit':
        raise AssertionError('a core state entered a disjoint core-free cycle')
    totals = {field: edge[field]+continuation[field] for field in FIELDS[:3]}
    totals['prefix_returns'] = 1+continuation['prefix_returns']
    return dict(event='return', endpoint=continuation['endpoint'], **totals)

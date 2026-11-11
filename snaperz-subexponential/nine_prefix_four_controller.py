"""Exact nine-cell passages to a two-small-coordinate core.

The 63 unbounded controller modes have 28 drifting lifted routes. Twelve
routes transfer along two pairs simultaneously, so several coordinates
can compete to determine the first exit. This is a first-core counter,
not a complete nine-cell period counter.
"""

from collections import Counter
from dataclasses import dataclass, replace
from functools import lru_cache

from eight_prefix_four_controller import FIELDS, compose, observations, physical
from five_cell_certificate import equal, match
from seven_channel_certificate import clock_add, normalize_clock
from six_return_certificate import transition


CUTS = (11, 17, 17, 17, 2)
BOUND = 17
MODE_BOUND = (sum(CUTS)-1)*24


def checked_point(point):
    point = tuple(point)
    if len(point) != 5 or any(type(x) is not int or x < 0 for x in point) or point[0] < 1:
        raise ValueError('five nonnegative suffix coordinates with a positive head required')
    return point


def in_bulk(point):
    return all(x >= cut for x, cut in zip(point, CUTS))


def in_core(point):
    return sum(x < BOUND for x in point) >= 2


def profile(point):
    small = [i for i, x in enumerate(point) if x < BOUND]
    if len(small) != 1 or point[small[0]] >= CUTS[small[0]]:
        raise ValueError('one small coordinate outside the rotation chamber required')
    return small[0], point[small[0]]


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


def compile_rule(suffix_box):
    if len(suffix_box) != 5:
        raise ValueError('five source intervals required')
    initial = ((1, 1),)*3+tuple(suffix_box)
    pending = [(initial, tuple((i, 0) for i in range(8)), (0,)*9, 0)]
    pre_states = 0
    for depth in range(4):
        following = []
        for box, state, clock, visits in pending:
            if depth and match(box, tuple((state[i], 1, 1) for i in range(3)))[0] is not None:
                raise AssertionError('premature first-H visit in native rule')
            pre_states += 1
            for part, added in observations(box, state):
                for domain, endpoint in transition(part, state):
                    following.append((domain, endpoint, clock_add(clock, state[0]), visits+added))
        pending = following
    if len(pending) != 1 or pending[0][0] != initial:
        raise AssertionError('source is not one unbounded affine native piece')
    box, state, clock, visits = pending[0]
    if not all(equal(x, (-1, 1), box) for x in state[:3]):
        raise AssertionError('native endpoint left H')
    endpoint = []
    for i, offset in state[3:]:
        if i >= 0 and box[i][0] == box[i][1]:
            i, offset = -1, box[i][0]+offset
        endpoint.append((i-3 if i >= 0 else -1, offset))
    return Rule(tuple(endpoint), normalize_clock(clock, box)[3:], visits, None, pre_states)


@lru_cache(maxsize=1)
def compiled_rules():
    rules = {}
    for index, cut in enumerate(CUTS):
        for fixed in range(int(index == 0), cut):
            box = tuple((fixed, fixed) if i == index else (BOUND, None) for i in range(5))
            rule = compile_rule(box)
            small = [(j, offset) for j, (i, offset) in enumerate(rule.endpoint)
                     if i < 0 and offset < CUTS[j]]
            if (len(small) != 1 or sorted(i for i, _ in rule.endpoint if i >= 0)
                    != [i for i in range(5) if i != index]):
                raise AssertionError('controller does not transport one defect and four free coordinates')
            rules[index, fixed] = replace(rule, target=small[0])
    if sorted(rule.target for rule in rules.values()) != sorted(rules):
        raise AssertionError('small-mode map is not a permutation')
    bulk = compile_rule(tuple((cut, None) for cut in CUTS))
    if (bulk.endpoint != ((1,-6),(2,0),(3,0),(4,15),(0,-9))
            or bulk.clock != (1,0,0,0,0,7) or bulk.visits != 1):
        raise AssertionError('false bulk rotation rule')
    return rules, bulk


@dataclass(frozen=True)
class Program:
    phases: tuple
    drift: tuple
    guard: tuple
    clock: tuple
    visits: int


@lru_cache(maxsize=None)
def program(source):
    rules, _ = compiled_rules()
    if source not in rules:
        raise ValueError('unknown controller mode')
    small, fixed = source
    state = tuple((-1, fixed) if i == small else (i, 0) for i in range(5))
    initial = state
    mode, seen, phases = source, {}, []
    guard, clock, visits = [0]*5, [0]*6, 0
    while (mode, tuple(i for i, _ in state)) not in seen:
        if len(phases) >= MODE_BOUND:
            raise AssertionError('finite lifted-mode bound exceeded')
        seen[mode, tuple(i for i, _ in state)] = len(phases)
        phases.append(mode)
        rule = rules[mode]
        for j, coefficient in enumerate(rule.clock[:-1]):
            origin, offset = state[j]
            clock[-1] += coefficient*offset
            if origin >= 0:
                clock[origin] += coefficient
        clock[-1] += rule.clock[-1]
        visits += rule.visits
        state, mode = compose(state, rule.endpoint), rule.target
        for j, (origin, offset) in enumerate(state):
            if j == mode[0]:
                continue
            if origin < 0:
                raise AssertionError('free controller coordinate became constant')
            guard[origin] = max(guard[origin], BOUND-offset)
    if seen[mode, tuple(i for i, _ in state)] != 0 or len(phases) > 20:
        raise AssertionError('route is not covered by the finite cyclic classification')
    drift = tuple(end[1]-begin[1] for begin, end in zip(initial, state))
    if sum(drift) or drift[small]:
        raise AssertionError('drift changes mass or the fixed defect')
    if any(drift) and len({clock[i] for i in range(5) if i != small}) != 1:
        raise AssertionError('drifting lap clock is not constant at fixed mass and mode')
    return Program(tuple(phases), drift, tuple(guard), tuple(clock), visits)


def count_until_core(a,b,c,d,e,work=None):
    point = source = checked_point((a,b,c,d,e))
    work = Counter() if work is None else work
    totals = dict.fromkeys(FIELDS, 0)
    def result(event):
        return dict(event=event, endpoint=physical(point), **totals)
    if in_bulk(point):
        word = (a,b-6,c-6,d-6,e+9)
        period = 1 if len(set(word)) == 1 else 5
        totals.update(elapsed=sum(word[:period])+7*period, terminal_visits=period,
                      head_one_returns=4*period, prefix_returns=period)
        return result('cycle')
    if in_core(point):
        return result('exit')
    mode = profile(point)
    plan, rules = program(mode), compiled_rules()[0]
    if any(plan.drift):
        if any(x < low for x, low in zip(point, plan.guard)):
            repeats = 0
        else:
            repeats = min((x-low)//(-delta)+1 for x, low, delta in zip(point, plan.guard, plan.drift) if delta < 0)
        lap_clock = plan.clock[-1]+sum(c*x for c, x in zip(plan.clock[:-1], point))
        if sum(c*d for c, d in zip(plan.clock[:-1], plan.drift)):
            raise AssertionError('lap clock changes along its translation')
        totals.update(elapsed=repeats*lap_clock, terminal_visits=repeats*plan.visits,
                      head_one_returns=repeats*4*len(plan.phases), prefix_returns=repeats*len(plan.phases))
        point = tuple(x+repeats*delta for x, delta in zip(point, plan.drift))
        work['summed_controller_laps'] += repeats
        work['controller_sum_queries'] += 1
    for phase in plan.phases:
        if profile(point) != phase:
            raise AssertionError('wrong controller phase')
        edge = rules[phase].apply(point)
        point = edge['endpoint'][4:]
        for field in FIELDS:
            totals[field] += edge[field]
        work['explicit_controller_steps'] += 1
        if in_core(point):
            return result('exit')
        if point == source:
            return result('cycle')
    raise AssertionError('maximal safe laps did not end at the core or a primitive cycle')


def first_core_return(a,b,c,d,e,work=None):
    from prefix_four_return import first_return
    point = checked_point((a,b,c,d,e))
    if in_bulk(point) or not in_core(point):
        raise ValueError('a non-bulk core source is required')
    work = Counter() if work is None else work
    edge = first_return(point, work)
    continuation = count_until_core(*edge['reduced'], work)
    if continuation['event'] != 'exit':
        raise AssertionError('a core state entered a disjoint core-free cycle')
    totals = {field: edge[field]+continuation[field] for field in FIELDS[:3]}
    totals['prefix_returns'] = 1+continuation['prefix_returns']
    return dict(event='return', endpoint=continuation['endpoint'], **totals)

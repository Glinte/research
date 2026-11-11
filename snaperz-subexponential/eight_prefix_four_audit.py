"""Independent first-core and primitive-cycle controls for the controller."""

from collections import Counter
import hashlib
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

from eight_prefix_four_controller import (BOUND, CUTS, FIELDS, compile_rule, compiled_rules, count_until_core, first_core_return,
                                          in_bulk, in_core, physical, route)
from five_cell_audit import reference_sweep, require
from prefix_four_return import first_return


def reference(point, work=None, *, ordinary=False, cap=2000000, bound=BOUND):
    work = Counter() if work is None else work
    source = state = physical(point)
    totals = dict.fromkeys(FIELDS, 0)
    bulk = in_bulk(point)
    if not bulk and in_core(point, bound):
        return dict(event='exit', endpoint=state, **totals)
    for _ in range(cap):
        if ordinary:
            totals['terminal_visits'] += state[-1] == 1
            state = reference_sweep(state, work)
            totals['elapsed'] += 1
            totals['head_one_returns'] += state[0] == 1
            if state[:4] != (1,)*4:
                continue
        else:
            edge = first_return(state[4:], work)
            state = edge['endpoint']
            for field in FIELDS[:3]:
                totals[field] += edge[field]
        totals['prefix_returns'] += 1
        if state == source:
            return dict(event='cycle', endpoint=state, **totals)
        if not bulk and in_core(state[4:], bound):
            return dict(event='exit', endpoint=state, **totals)
    raise AssertionError('independent first-core reference cap exceeded')


def three_phase_formula(b, c, d):
    """Closed first-core formula for (3,b,c,d), b>=68,c>=78,d>=64.

    Its three-H lap moves ten units from d to b, has clock M+10 and
    four terminal visits. The last lap exits after two or three H steps.
    """
    if b < 68 or c < 78 or d < 64:
        raise ValueError('b>=68,c>=78,d>=64 required')
    q, residue = divmod(d-64, 10)
    new_b, new_d, clock = b+10*q, 64+residue, b+c+d+17
    if residue < 2:
        endpoint = (new_d-2, 9, new_b+10, c-14)
        elapsed, visits, returns = q*clock+new_b+c+12, 4*q+3, 3*q+2
    else:
        endpoint = (3, new_b+10, c, new_d-10)
        elapsed, visits, returns = (q+1)*clock, 4*(q+1), 3*(q+1)
    return dict(event='exit', endpoint=physical(endpoint), elapsed=elapsed,
                terminal_visits=visits, head_one_returns=4*returns, prefix_returns=returns)


def ordinary_core_return(point, work, *, bound=BOUND):
    state, totals = physical(point), dict.fromkeys(FIELDS, 0)
    while True:
        totals['terminal_visits'] += state[-1] == 1
        state = reference_sweep(state, work)
        totals['elapsed'] += 1
        totals['head_one_returns'] += state[0] == 1
        if state[:4] == (1,)*4:
            totals['prefix_returns'] += 1
            if in_core(state[4:], bound):
                return dict(event='return', endpoint=state, **totals)
        require(totals['elapsed'] < 2000000, 'ordinary positive core return cap')


@lru_cache(maxsize=1)
def core_entry_certificate():
    rule = compile_rule(((94, 94), (78, None), (9, 9), (56, 56)))
    require(rule.endpoint == ((1, -6), (-1, 9), (-1, 70), (-1, 86)), 'unbounded core entrance endpoint')
    require(rule.clock == (0, 0, 0, 0, 101) and rule.visits == 1, 'unbounded core entrance readout')
    return dict(symbolic_pre_states=rule.pre_states, clock=rule.clock,
                endpoint=rule.endpoint, terminal_visits=rule.visits)


def core_formula(d):
    # From (94,d+4,9,56), two H steps reach (3,70,100,d-10).
    # Both intermediate H endpoints are outside the core when d>=74.
    if d < 74:
        raise ValueError('d>=74 required')
    core_entry_certificate()
    answer = three_phase_formula(70, 100, d-10)
    answer['event'] = 'return'
    answer['elapsed'] += d+106
    answer['terminal_visits'] += 2
    answer['head_one_returns'] += 8
    answer['prefix_returns'] += 2
    return answer


def audit():
    rules, bulk = compiled_rules()
    ordinary_work, numeric_work = Counter(), Counter()
    controls, events, routes, examples = Counter(), Counter(), [], []
    for key, rule in rules.items():
        prefix, lap, drift = route(key)
        require(not prefix and len(lap) <= 12, 'complete finite controller route')
        routes.append(dict(source=key, lap=lap, drift=drift, clock=rule.clock,
                           endpoint=rule.endpoint, terminal_visits=rule.visits))
        for free in product((64, 65, 100), repeat=3):
            values = iter(free)
            point = tuple(key[1] if i == key[0] else next(values) for i in range(4))
            answer = count_until_core(*point)
            require(answer == reference(point, ordinary_work, ordinary=True), 'ordinary first-core passage/cycle')
            controls['ordinary_passages'] += 1
            events[answer['event']] += 1
        huge = tuple(key[1] if i == key[0] else (i+1)*2**1000+100 for i in range(4))
        edge = first_return(huge, numeric_work)
        expected = rule.apply(huge)
        require(all(edge[field] == expected[field] for field in ('endpoint',)+FIELDS[:3]), 'binary native rule')
        controls['binary_rules'] += 1
        if any(drift):
            decreasing = next(i for i, delta in enumerate(drift) if delta < 0)
            huge = tuple(100 if i == decreasing else x for i, x in enumerate(huge))
        answer = count_until_core(*huge)
        require(answer == reference(huge, numeric_work, cap=1000), 'complete numerical controller replay')
        controls['binary_passages'] += 1

    for point in ((10, 16, 16, 2), (10, 17, 16, 2), (10, 17, 16, 3),
                  (100, 100, 100, 100), (1, 1, 1, 1)):
        require(count_until_core(*point) == reference(point, ordinary_work, ordinary=True), 'bulk/core boundaries')
        controls['bulk_or_core'] += 1
    for b, c, d in product((68, 100), (78, 100), range(64, 104)):
        expected = three_phase_formula(b, c, d)
        require(count_until_core(3, b, c, d) == expected, 'three-phase closed formula')
        require(expected == reference((3, b, c, d), ordinary_work, ordinary=True), 'ordinary closed-form check')
        controls['ordinary_formula'] += 1
    for residue in range(10):
        d, work = 64+residue+10*2**1000, Counter()
        answer = count_until_core(3, 68, 78, d, work)
        require(answer == three_phase_formula(68, 78, d), 'binary enormous-lap closed formula')
        require(work['explicit_controller_steps'] <= 3, 'bounded final partial lap')
        examples.append(dict(source=(3, 68, 78, d), result=answer, construction=dict(work),
                             evidence='exact three-phase formula; not an ordinary long-passage replay'))

    for d in range(74, 174):
        point = (94, d+4, 9, 56)
        answer = first_core_return(*point)
        require(answer == ordinary_core_return(point, ordinary_work), 'ordinary positive first-core return')
        require(answer == core_formula(d), 'core formula at the stopping boundary')
        controls['ordinary_core_returns'] += 1
    core_examples = []
    for residue in range(10):
        d, work = 84+residue+10*2**1000, Counter()
        answer = first_core_return(94, d+4, 9, 56, work)
        require(answer == core_formula(d), 'binary positive core-return formula')
        core_examples.append(dict(source=(94, d+4, 9, 56), result=answer, construction=dict(work),
                                  evidence='exact two-H entrance and three-phase formula; not an ordinary replay'))

    lower_work = Counter()
    lower_rules, lower_bulk = compiled_rules(16)
    require(lower_rules == rules and lower_bulk == bulk, 'unchanged unbounded rules at threshold 16')
    for key in lower_rules:
        for free in product((16, 17, 30), repeat=3):
            values = iter(free)
            point = tuple(key[1] if i == key[0] else next(values) for i in range(4))
            require(count_until_core(*point, bound=16) == reference(point, lower_work, ordinary=True, bound=16),
                    'ordinary lower-threshold passage/cycle')
            controls['ordinary_lower_threshold_passages'] += 1

    directory = Path(__file__).resolve().parent
    files = set(json.loads((directory/'results/prefix-four-return.json').read_text())['source_sha256'])
    files.update(('eight_prefix_four_controller.py', 'eight_prefix_four_audit.py', 'test_eight_prefix_four.py'))
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in sorted(files)},
                controller_profiles=len(rules), symbolic_pre_states=sum(rule.pre_states for rule in rules.values())+bulk.pre_states,
                zero_drift_profiles=sum(not any(row['drift']) for row in routes),
                drifting_profiles=sum(any(row['drift']) for row in routes),
                maximum_lap=max(len(row['lap']) for row in routes), routes=routes,
                core_entry_certificate=core_entry_certificate(),
                controls=dict(controls), ordinary_events=dict(events), ordinary_work=dict(ordinary_work),
                lower_threshold=16, lower_threshold_ordinary_work=dict(lower_work),
                numeric_reference_work=dict(numeric_work), binary_examples=examples, binary_core_returns=core_examples,
                limitations=['Core sources outside the bulk return an exact time-zero exit.',
                             'This controller stops at the core; eight_prefix_four_interval.py supplies complete H-family counts.',
                             'No growing-width canonical complexity bound follows.'])


if __name__ == '__main__':
    report = audit()
    Path('results/eight-prefix-four-controller.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({key: report[key] for key in ('controller_profiles', 'symbolic_pre_states', 'zero_drift_profiles',
                                                  'drifting_profiles', 'maximum_lap', 'controls',
                                                  'ordinary_events', 'ordinary_work')}, indent=2))

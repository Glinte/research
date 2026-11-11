"""Independent ordinary and head-section controls for the nine-cell controller."""

from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path

from five_cell_audit import reference_sweep, require
from nine_prefix_four_controller import (BOUND, CUTS, FIELDS, compiled_rules, count_until_core,
                                         first_core_return, in_bulk, in_core, physical, program)
from prefix_four_return import first_return


def reference(point, work=None, *, ordinary=False, positive=False, cap=2000000):
    work = Counter() if work is None else work
    source = state = physical(point)
    totals = dict.fromkeys(FIELDS, 0)
    bulk = in_bulk(point)
    if not positive and not bulk and in_core(point):
        return dict(event='exit', endpoint=source, **totals)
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
        if positive and in_core(state[4:]):
            return dict(event='return', endpoint=state, **totals)
        if state == source:
            return dict(event='cycle', endpoint=state, **totals)
        if not bulk and in_core(state[4:]):
            return dict(event='exit', endpoint=state, **totals)
    raise AssertionError('independent passage reference cap exceeded')


def audit():
    rules, bulk = compiled_rules()
    controls, events, ordinary_work, numeric_work = Counter(), Counter(), Counter(), Counter()
    programs = []
    for mode, rule in rules.items():
        plan = program(mode)
        programs.append(dict(mode=mode, phases=plan.phases, drift=plan.drift, guard=plan.guard,
                             clock=plan.clock, terminal_visits=plan.visits))
        for free in product((17,18,40), repeat=4):
            values = iter(free)
            point = tuple(mode[1] if i == mode[0] else next(values) for i in range(5))
            actual = count_until_core(*point)
            require(actual == reference(point, ordinary_work, ordinary=True), 'ordinary controller passage')
            events[actual['event']] += 1
            controls['ordinary_passages'] += 1
        huge = tuple(mode[1] if i == mode[0] else (i+1)*2**1000+100 for i in range(5))
        edge = first_return(huge, numeric_work)
        expected = rule.apply(huge)
        require(all(edge[field] == expected[field] for field in ('endpoint',)+FIELDS[:3]), 'binary native rule')
        controls['binary_native_rules'] += 1
        # Bound a decreasing coordinate, then replay every H return; this
        # independently checks each possible competitor without a huge walk.
        decreasing = [i for i, delta in enumerate(plan.drift) if delta < 0]
        for index in decreasing or [None]:
            point = tuple(100 if i == index else x for i, x in enumerate(huge))
            require(count_until_core(*point) == reference(point, numeric_work, cap=2000), 'binary bounded-lap replay')
            controls['binary_passages'] += 1
    for point in ((11,17,17,17,2),(12,18,18,18,3),(11,18,17,17,2),(100,100,100,100,100),(1,1,1,1,1)):
        require(count_until_core(*point) == reference(point, ordinary_work, ordinary=True), 'bulk/core boundary')
        controls['bulk_or_core'] += 1
    for point in ((1,1,1,1,1),(37,35,36,6,13),(42,50,41,6,13),(82,70,53,6,13)):
        require(first_core_return(*point) == reference(point, ordinary_work, ordinary=True, positive=True),
                'ordinary positive core return')
        controls['ordinary_core_returns'] += 1

    directory = Path(__file__).resolve().parent
    dependencies = json.loads((directory/'results/eight-prefix-four-controller.json').read_text())['source_sha256']
    for name, digest in dependencies.items():
        require(hashlib.sha256((directory/name).read_bytes()).hexdigest() == digest, 'preceding controller source hash')
    files = set(dependencies) | {'nine_prefix_four_controller.py','nine_prefix_four_audit.py','test_nine_prefix_four.py'}
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in sorted(files)},
                modes=len(rules), symbolic_pre_states=sum(r.pre_states for r in rules.values())+bulk.pre_states,
                maximum_lap=max(len(p['phases']) for p in programs),
                zero_drift_modes=sum(not any(p['drift']) for p in programs),
                one_pair_modes=sum(sum(d<0 for d in p['drift'])==1 for p in programs),
                two_pair_modes=sum(sum(d<0 for d in p['drift'])==2 for p in programs),
                programs=programs, controls=dict(controls), events=dict(events),
                ordinary_work=dict(ordinary_work), numeric_work=dict(numeric_work),
                limitations=['First-core passages and positive core returns only; no complete nine-cell counter.',
                             'The two-dimensional core map requires a further exact reduction.',
                             'The bulk threshold exceeds canonical suffix mass, so this controller alone does not accelerate canonical counting.'])


if __name__ == '__main__':
    report = audit()
    Path('results/nine-prefix-four-controller.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({key: report[key] for key in ('modes','symbolic_pre_states','maximum_lap','zero_drift_modes',
                                                  'one_pair_modes','two_pair_modes','controls','events','ordinary_work')}, indent=2))

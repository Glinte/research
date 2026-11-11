"""Independent sweep controls and whole-chart checks for the eight-cell counter."""

from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path
from random import Random

from eight_prefix_four_controller import FIELDS, compiled_rules, first_core_return, in_bulk, in_core, physical
from eight_prefix_four_interval import SectionModel, count
from eight_prefix_four_native import compiled_returns
from eight_prefix_four_section import BOUND, CHART_BOUND, address, chart, compile_chart, program
from five_cell_audit import reference_sweep, require
from polynomial_interval_orbits import evaluate
from prefix_four_return import first_return
from six_interval_counter import value


def ordinary_cycle(point, work=None, *, cap=2000000):
    work = Counter() if work is None else work
    source = state = physical(point)
    totals = dict.fromkeys(FIELDS+('core_returns',), 0)
    for _ in range(cap):
        totals['terminal_visits'] += state[-1] == 1
        state = reference_sweep(state, work)
        totals['elapsed'] += 1
        totals['head_one_returns'] += state[0] == 1
        if state[:4] == (1,)*4:
            totals['prefix_returns'] += 1
            tail = state[4:]
            totals['core_returns'] += tail[0] > 0 and not in_bulk(tail) and in_core(tail, BOUND)
        if state == source:
            return dict(event='cycle', endpoint=source, **totals)
    raise AssertionError('ordinary complete-cycle control cap exceeded')


def numerical_cycle(point, work=None, *, cap=10000):
    """Replay individual H returns, without the new native or interval code."""
    work = Counter() if work is None else work
    state, totals = tuple(point), dict.fromkeys(FIELDS+('core_returns',), 0)
    for _ in range(cap):
        edge = first_return(state, work)
        state = edge['reduced']
        for field in FIELDS[:3]:
            totals[field] += edge[field]
        totals['prefix_returns'] += 1
        totals['core_returns'] += state[0] > 0 and not in_bulk(state) and in_core(state, BOUND)
        if state == point:
            return dict(event='cycle', endpoint=physical(point), **totals)
    raise AssertionError('individual-H complete-cycle control cap exceeded')


def check_chart(mass, key):
    source = chart(mass, key)[1]
    controls = Counter()
    for piece in compile_chart(mass, key):
        low, high = piece.domain
        controls['pieces'] += 1
        for parameter in sorted({low, high, (low+high)//2}):
            point = tuple(value(x, parameter) for x in source)
            require(piece.apply(parameter) == first_core_return(*point, bound=BOUND), 'whole-chart numerical return')
            controls['point_controls'] += 1
    return controls


def check_model(model, work, *, all_points=False):
    controls = Counter()
    for arc in model.arcs:
        ranks = range(arc.lo, arc.hi+1) if all_points else sorted({arc.lo, arc.hi, (arc.lo+arc.hi)//2})
        for rank in ranks:
            point = model.unrank(rank)
            require(model.rank(point) == rank, 'rank bijection')
            edge = first_core_return(*point, work, bound=BOUND)
            require(model.unrank(arc.sign*rank+arc.shift) == edge['endpoint'][4:], 'ranked endpoint')
            require(tuple(evaluate(p, rank) for p in arc.weights) == tuple(edge[f] for f in FIELDS)+(1,),
                    'ranked affine weights')
            controls['ranked_point_controls'] += 1
        controls['arcs'] += 1
    controls['charts'] += len(model.charts)
    return controls


def audit():
    pieces, construction = compiled_returns()
    programs = [program(mode) for mode in compiled_rules(BOUND)[0]]
    native_work, ordinary_work, numeric_work = Counter(), Counter(), Counter()
    for piece in pieces:
        for binary in (False, True):
            point = tuple(low+(i+1)*2**1000 if binary and high is None else low
                          for i, (low, high) in enumerate(piece.box))
            expected = first_return(point, native_work)
            answer = piece.apply(point)
            require(all(answer[f] == expected[f] for f in ('endpoint',)+FIELDS[:3]), 'independent native return')
    print('native boxes checked', len(pieces), flush=True)

    small_models, small_cycles, seen = Counter(), 0, set()
    for mass in range(1, 11):
        for a in range(1, mass+1):
            for b in range(mass-a+1):
                for c in range(mass-a-b+1):
                    point = (a, b, c, mass-a-b-c)
                    if point in seen:
                        continue
                    model = SectionModel(point)
                    small_models.update(check_model(model, numeric_work, all_points=True))
                    seen.update(model.unrank(rank) for rank in range(1, model.size+1))
                    require(model.count() == ordinary_cycle(point, ordinary_work), 'ordinary whole interval cycle')
                    small_cycles += 1
    print('small models checked', len(seen), 'cycles', small_cycles, flush=True)

    extra_sources = [(0,)+tail for tail in product(range(4), repeat=3)]
    extra_sources += [(10,16,16,2), (10,17,16,3), (100,100,100,100), (9,5,7,3), (1,1,97,83)]
    for point in extra_sources:
        require(count(*point) == ordinary_cycle(point, ordinary_work), 'ordinary dispatcher cycle')

    random = Random(8140)
    chart_controls, charts = Counter(), 0
    for _ in range(200):
        point = [random.randrange(BOUND) for _ in range(4)]
        for i in random.sample(range(4), 2):
            point[i] = random.randrange(BOUND, 10000)
        point[0] = max(point[0], 1)
        if in_bulk(point):
            continue
        key, _ = address(point)
        for mass in (sum(point), sum(point)+40*2**200):
            chart_controls.update(check_chart(mass, key))
            charts += 1
    print('whole charts checked', charts, dict(chart_controls), flush=True)

    # Construction/coverage only: the large generic component is expensive
    # in the present weighted engine. Do not report a full count for it.
    large = SectionModel((3,150,100,10))
    large_controls = dict(charts=len(large.charts), arcs=len(large.arcs), section_states=large.size,
                          evidence='complete source and image interval partitions; no full weighted count')

    binary_examples = []
    huge = 40*2**1000
    for point in ((1,1,huge+17,3), (1,1,huge+17,huge+3), (2,1,huge+17,0)):
        work = Counter()
        answer = count(*point, work)
        require(answer == numerical_cycle(point, numeric_work), 'binary complete H-cycle replay')
        model_check = None
        if point[0]:
            model_check = dict(check_model(SectionModel(point), numeric_work))
        binary_examples.append(dict(source=point, result=answer, construction=dict(work), model_controls=model_check,
                                    evidence='certified weighted intervals and independent individual-H replay; no ordinary long replay'))

    directory = Path(__file__).resolve().parent
    dependencies = json.loads((directory/'results/eight-prefix-four-controller.json').read_text())['source_sha256']
    for name, digest in dependencies.items():
        require(hashlib.sha256((directory/name).read_bytes()).hexdigest() == digest, 'controller audit source hash')
    files = set(dependencies) | {'eight_prefix_four_native.py', 'eight_prefix_four_section.py',
                                'eight_prefix_four_interval.py', 'eight_prefix_four_interval_audit.py',
                                'test_eight_prefix_four_interval.py', 'seven_boundary_symbolic.py',
                                'six_interval_counter.py', 'polynomial_interval_orbits.py', 'affine_interval_orbits.py'}
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in sorted(files)},
                construction=construction, core_threshold=BOUND, chart_bound=CHART_BOUND,
                certified_controller_programs=len(programs), mass_only_drifting_clocks=sum(any(p.drift) for p in programs),
                native_corner_controls=len(pieces), native_binary_controls=len(pieces),
                small_models=dict(small_models), small_model_states=len(seen), small_ordinary_cycles=small_cycles,
                extra_ordinary_cycles=len(extra_sources), whole_charts=charts, chart_controls=dict(chart_controls),
                large_closed_model=large_controls, ordinary_work=dict(ordinary_work),
                native_reference_work=dict(native_work), numeric_reference_work=dict(numeric_work),
                binary_examples=binary_examples,
                limitations=['Complete only for eight-cell four-one-prefix states and their orbit phases.',
                             'Generic chart closures can have tens of thousands of pieces; current summation is slow there.',
                             'No growing-width canonical period bound or subexponential algorithm follows.'])


if __name__ == '__main__':
    report = audit()
    Path('results/eight-prefix-four-interval.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({key: report[key] for key in ('construction', 'core_threshold', 'chart_bound', 'small_models',
                                                  'small_ordinary_cycles', 'extra_ordinary_cycles', 'chart_controls',
                                                  'large_closed_model', 'ordinary_work')}, indent=2))

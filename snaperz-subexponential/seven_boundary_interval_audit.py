"""Independent ordinary, numerical-Q, and explicit graph controls."""

from bisect import bisect_right
from collections import Counter
import hashlib
import json
from pathlib import Path

from five_cell_audit import reference_sweep, require
from seven_boundary_interval import FIELDS, SectionModel, count_until_corner, physical
from seven_boundary_numeric import first_return


ORDINARY_CASES = ((66, 2, 70), (66, 2, 130), (66, 3, 129), (4, 100, 96),
                  (67, 3, 80), (63, 80, 84), (64, 7, 68), (65, 7, 69),
                  (64, 64, 64), (80, 84, 90), (66, 67, 65), (65, 64, 68),
                  (65, 1, 128), (64, 68, 65), (100, 92, 96))
NUMERIC_CASES = ((66, 9871, 59), (67, 3, 926), (4, 500, 492),
                 (5000, 7, 4989), (5001, 7, 4988), (5003, 7, 4986),
                 (5001, 3, 4992), (5003, 3, 4990), (59, 5000, 4937))


def ordinary_count(point, work=None, *, bound=64):
    source = physical(point)
    state = source
    totals = dict.fromkeys(FIELDS, 0)
    work = Counter() if work is None else work
    while True:
        totals['terminal_visits'] += state[-1] == 1
        state = reference_sweep(state, work)
        totals['elapsed'] += 1
        totals['head_one_returns'] += state[0] == 1
        require(totals['elapsed'] <= 8000000, 'ordinary counter cap')
        on_q = state[0] == state[1] == state[3] == state[6] == 1
        totals['boundary_returns'] += on_q
        if on_q:
            small = sum(state[i] < bound for i in (2, 4, 5))
            totals['sigma_visits'] += small >= 1
            event = 'cycle' if state == source else 'exit' if small >= 2 else None
            if event:
                return dict(event=event, endpoint=state, **totals)


def numerical_count(point, work=None, cap=100000, *, bound=64):
    source = tuple(point)
    totals = dict.fromkeys(FIELDS, 0)
    work = Counter() if work is None else work
    for _ in range(cap):
        step = first_return(*point, work, thin_lower=2 if bound == 18 else 8)
        for name in FIELDS[:3]:
            totals[name] += step[name]
        point = tuple(step['endpoint'][i] for i in (2, 4, 5))
        totals['boundary_returns'] += 1
        totals['sigma_visits'] += min(point) < bound
        event = 'cycle' if point == source else 'exit' if sum(x < bound for x in point) >= 2 else None
        if event:
            return dict(event=event, endpoint=physical(point), **totals)
    raise AssertionError('numerical Q-return cap exceeded')


def explicit_model_count(model, cap=100000):
    arcs = sorted(model.arcs, key=lambda arc: arc.lo)
    starts = [arc.lo for arc in arcs]
    weight_starts = [weight.lo for weight in model.weights]
    position, totals = model.root, [0]*5
    for _ in range(cap):
        weight = model.weights[bisect_right(weight_starts, position)-1]
        terms = weight.at(position)[:5]
        require(all(x % model.denominator == 0 for x in terms), 'explicit weight scaling')
        totals = [x+y//model.denominator for x, y in zip(totals, terms)]
        arc = arcs[bisect_right(starts, position)-1]
        require(arc.lo <= position <= arc.hi, 'explicit source arc')
        position = arc.sign*position+arc.shift
        if position == model.root:
            event, endpoint = 'cycle', model.source
        elif position in model.corners_by_rank:
            event, endpoint = 'exit', model.corners_by_rank[position]
        else:
            continue
        return dict(event=event, endpoint=physical(endpoint), **dict(zip(FIELDS, totals)))
    raise AssertionError('explicit interval-walk cap exceeded')


def closed_family(q, s, r, j):
    point = (4*q-2, r+5*j, 7-r+5*(s-j))
    mass = sum(point)+4
    require(q >= 17 and s >= 25 and r in (2, 3) and 0 <= j <= s, 'closed-family guard')
    result = dict(event='cycle', endpoint=physical(point), elapsed=(s+1)*(q*(mass+12)+5),
                  terminal_visits=5*q*(s+1)+1, head_one_returns=(s+1)*(8*q+2),
                  boundary_returns=s+1, sigma_visits=25)
    return point, result


def audit():
    ordinary, numerical, construction = Counter(), Counter(), Counter()
    events, examples = Counter(), []
    for point in ORDINARY_CASES:
        work = Counter()
        answer = count_until_corner(*point, work)
        require(answer == ordinary_count(point, ordinary), 'ordinary cycle or first-corner comparison')
        events[answer['event']] += 1
        for key, value in work.items():
            label = key if key.startswith('maximum_') else 'maximum_'+key
            construction[label] = max(construction[label], value)
    for point in NUMERIC_CASES:
        work = Counter()
        model = SectionModel(point, work)
        answer = model.count()
        require(answer == numerical_count(point, numerical), 'independent numerical Q iteration')
        require(answer == explicit_model_count(model), 'explicit directed interval walk')
        examples.append(dict(source=point, result=answer, charts=len(model.charts), pieces=len(model.arcs),
                             virtual_state_bits=model.size.bit_length(), rounds=work['rounds']))
        for key, value in work.items():
            label = key if key.startswith('maximum_') else 'maximum_'+key
            construction[label] = max(construction[label], value)
    exhaustive, corner_targets = Counter(), set()
    mass = 160
    for b in range(1, mass-3):
        for a in range(mass-3-b):
            c = mass-4-b-a
            point = b, a, c
            if sum(x >= 64 for x in point) < 2:
                continue
            work = Counter()
            answer = count_until_corner(*point, work)
            require(answer == numerical_count(point), 'complete small-mass source comparison')
            exhaustive['sources'] += 1
            exhaustive[answer['event']] += 1
            exhaustive['maximum_charts'] = max(exhaustive['maximum_charts'], work['compiled_charts'])
            exhaustive['maximum_Q_returns'] = max(exhaustive['maximum_Q_returns'], answer['boundary_returns'])
            if answer['event'] == 'exit':
                corner_targets.add(answer['endpoint'])
    binary = []
    q, s = 2**700+17, 2**1000+25
    for r in (2, 3):
        for j in (0, s//2):
            point, expected = closed_family(q, s, r, j)
            work = Counter()
            answer = count_until_corner(*point, work)
            require(answer == expected, 'independent binary closed-family formula')
            binary.append(dict(kind='closed_family', r=r, starts_in_bulk=bool(j),
                               parameter_bits=max(map(int.bit_length, point)), clock_bits=answer['elapsed'].bit_length(),
                               q_return_bits=answer['boundary_returns'].bit_length(), charts=work['compiled_charts'],
                               rounds=work['rounds']))
    point = (5001+120*2**1000, 3, 4992+120*2**1000)
    work = Counter()
    answer = count_until_corner(*point, work)
    step = first_return(*point)
    next_point = tuple(step['endpoint'][i] for i in (2, 4, 5))
    later = count_until_corner(*next_point)
    require(answer['event'] == later['event'] == 'exit' and answer['endpoint'] == later['endpoint'], 'binary phase endpoint')
    for name in FIELDS[:3]:
        require(answer[name] == step[name]+later[name], 'binary phase clock/count transport')
    require(answer['boundary_returns'] == 1+later['boundary_returns'], 'binary Q count transport')
    require(answer['sigma_visits'] == int(min(next_point) < 64)+later['sigma_visits'], 'binary Sigma count transport')
    binary.append(dict(kind='first_corner_phase_transport', parameter_bits=max(map(int.bit_length, point)),
                       clock_bits=answer['elapsed'].bit_length(), q_return_bits=answer['boundary_returns'].bit_length(),
                       sigma_visit_bits=answer['sigma_visits'].bit_length(), charts=work['compiled_charts'],
                       rounds=work['rounds'], virtual_state_bits=work['maximum_model_state_bits']))
    directory = Path(__file__).resolve().parent
    files = ('seven_boundary_interval.py', 'seven_boundary_interval_audit.py', 'test_seven_boundary_interval.py',
             'seven_boundary_section.py', 'seven_boundary_faces.py', 'seven_boundary_bulk.py',
             'seven_boundary_bulk_passage.py', 'seven_boundary_symbolic.py', 'seven_boundary_outer_transfer.py',
             'seven_boundary_three_transfer.py', 'seven_boundary_numeric.py', 'seven_boundary_reset_rules.py',
             'seven_boundary_drift_certificate.py', 'seven_boundary_certificate.py', 'seven_channel_certificate.py',
             'six_return_certificate.py', 'five_cell_certificate.py', 'four_cell_dynamics.py',
             'binary_mass_retiming.py', 'five_cell_audit.py', 'six_interval_counter.py',
             'polynomial_interval_orbits.py', 'affine_interval_orbits.py')
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in files},
                ordinary_replays=len(ORDINARY_CASES), ordinary_events=dict(events), reference_work=dict(ordinary),
                numerical_Q_controls=len(NUMERIC_CASES), explicit_graph_controls=len(NUMERIC_CASES),
                exhaustive_control=dict(mass=mass, distinct_corner_targets=len(corner_targets), **exhaustive),
                numerical_work=dict(numerical), construction=dict(construction), examples=examples, binary_controls=binary,
                limitations=['A first-corner answer stops there; corner outgoing returns remain unresolved.',
                             'Binary phase transport checks consistency, not an independent huge-orbit replay.',
                             'Fixed width seven does not establish the growing-width canonical goal.'])


if __name__ == '__main__':
    report = audit()
    Path('results/seven-boundary-interval.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({key: report[key] for key in ('ordinary_replays', 'ordinary_events', 'reference_work',
                                                  'numerical_Q_controls', 'exhaustive_control',
                                                  'construction', 'binary_controls')}, indent=2))

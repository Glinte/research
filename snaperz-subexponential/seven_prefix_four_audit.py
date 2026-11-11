"""Independent sweep and arithmetic controls for the complete H counter."""

from collections import Counter
import hashlib
from itertools import product
import json
from math import lcm
from pathlib import Path

from five_cell_audit import reference_sweep, require
from four_cell_dynamics import section_prefix, section_return
from polynomial_interval_orbits import evaluate
from seven_boundary_corner_counter import count as previous_count
from seven_boundary_prefix_counter import count as boundary_count
from seven_prefix_four_interval import CUTS, FIELDS, SectionModel, count, in_bulk
from seven_prefix_four_return import compiled_returns, first_return, physical


def ordinary_first_return(point, work=None):
    work = Counter() if work is None else work
    state, elapsed, visits, returns = physical(point), 0, 0, 0
    while True:
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        elapsed += 1
        returns += state[0] == 1
        if state[:4] == (1, 1, 1, 1):
            return dict(endpoint=state, elapsed=elapsed, terminal_visits=visits, head_one_returns=returns)
        require(not (state[0] == state[1] == state[3] == state[-1] == 1), 'Q before positive H return')
        require(elapsed < 2000000, 'ordinary H-return control cap')


def numerical_first_return(point, work=None):
    work = Counter() if work is None else work
    z, elapsed, visits = (1, 1, 1)+point, 0, 0
    for returns in range(1, 5):
        visits += section_prefix(z, z[0]+1, work)
        z, duration = section_return(z, work)
        elapsed += duration
        if z[:3] == (1, 1, 1):
            return dict(endpoint=(1,)+z, elapsed=elapsed, terminal_visits=visits, head_one_returns=returns)
        require(not (z[0] == z[2] == z[-1] == 1), 'numerical Q before H return')
    raise AssertionError('numerical H-return bound')


def ordinary_cycle(point, work=None):
    work = Counter() if work is None else work
    source = state = physical(point)
    totals = dict.fromkeys(FIELDS, 0)
    while True:
        totals['terminal_visits'] += state[-1] == 1
        state = reference_sweep(state, work)
        totals['elapsed'] += 1
        totals['head_one_returns'] += state[0] == 1
        q_visit = state[0] == state[1] == state[3] == state[-1] == 1
        if q_visit:
            require(state[2] == 1, 'Q orbit preserves b=1')
        totals['boundary_returns'] += q_visit
        totals['sigma_visits'] += q_visit
        if state == source:
            return dict(event='cycle', endpoint=source, **totals)
        require(totals['elapsed'] < 2000000, 'ordinary cycle control cap')


def check_model(suffix_mass, work=None):
    model = SectionModel(suffix_mass)
    counts = Counter()
    for arc in model.arcs:
        for rank in range(arc.lo, arc.hi+1):
            point = model.unrank(rank)
            require(model.rank(point) == rank, 'prefix model rank bijection')
            expected = ordinary_first_return(point, work)
            require(model.unrank(arc.sign*rank+arc.shift) == expected['endpoint'][4:], 'ranked endpoint')
            actual = tuple(evaluate(p, rank) for p in arc.weights)
            require(actual == tuple(expected[field] for field in FIELDS[:3])+(int(point[2] == 1),)*2+(1,),
                    'ranked return weights')
            counts['ranked_points'] += 1
    require(counts['ranked_points'] == model.size, 'all model states checked')
    counts['charts'], counts['pieces'] = len(model.charts), len(model.arcs)
    return counts


def audit():
    pieces, construction = compiled_returns()
    ordinary_work, binary_work = Counter(), Counter()
    for piece in pieces:
        point = tuple(low for low, _ in piece.box[3:])
        require(piece.apply((1, 1, 1)+point) == ordinary_first_return(point, ordinary_work), 'ordinary native H rule')
        point = tuple(low+(i+1)*2**1000 if high is None else low for i, (low, high) in enumerate(piece.box[3:]))
        require(piece.apply((1, 1, 1)+point) == numerical_first_return(point, binary_work), 'binary native H rule')
    model_controls = Counter()
    for mass in range(36):
        model_controls.update(check_model(mass, ordinary_work))
    print('all native rules and small ranked models checked', flush=True)

    cycles, points, ordinary_answers = [], set(), {}
    for point in product(range(7), repeat=3):
        points.add(point)
    points.update((a, 59-a, 1) for a in range(60))
    points.update(((9, 15, 2), (10, 15, 2), (100, 106, 93), (100, 107, 93)))
    for point in sorted(points):
        answer = count(*point)
        ordinary_answers[point] = ordinary_cycle(point, ordinary_work)
        require(answer == ordinary_answers[point], 'complete ordinary H cycle')
        if point in ((1, 58, 1), (49, 10, 1), (50, 9, 1)):
            cycles.append(dict(source=point, result=answer))
    print('complete ordinary cycles checked', len(points), flush=True)

    census = Counter()
    for b in range(1, 61):
        for a in range(61-b):
            c = 60-b-a
            previous = previous_count(b, a, c, three_lower=0, extra_transfers=True)
            answer = boundary_count(b, a, c)
            census['sources'] += 1
            census[answer['event']] += 1
            if b == 1:
                require(answer == ordinary_answers[a, c, 1], 'complete b=1 ordinary comparison')
            else:
                require(answer == previous, 'unchanged b>=2 dispatch')
            if previous['event'] == 'cycle':
                require(answer == previous, 'retained complete result')
                census['retained_cycles'] += 1
            elif answer['event'] == 'cycle':
                census['new_cycles'] += 1
    print('combined mass-64 census checked', dict(census), flush=True)

    separated = []
    for residue in range(6):
        c = 6*2**1000+residue
        answer = count(0, c, 1)
        period = lcm(6, c+1)
        require(answer == dict(event='cycle', endpoint=physical((0, c, 1)), elapsed=period,
                               terminal_visits=period//(c+1), head_one_returns=period//3,
                               boundary_returns=1, sigma_visits=1), 'binary independent product-cycle formula')
        separated.append(dict(parameter_bits=c.bit_length(), clock_bits=period.bit_length()))
    binary_examples = []
    for point in ((1, 58+360*2**1000, 1), (50+360*2**1000, 9, 1)):
        work = Counter()
        answer = count(*point, work)
        next_point = numerical_first_return(point)['endpoint'][4:]
        phase = count(*next_point)
        require(all(answer[field] == phase[field] for field in FIELDS), 'binary first-H phase transport')
        binary_examples.append(dict(source=point, result=answer, construction=dict(work),
                                    evidence='certified interval component and independent first-H phase transport; not a full orbit replay'))

    directory = Path(__file__).resolve().parent
    files = ('seven_prefix_four_return.py', 'seven_prefix_four_interval.py', 'seven_prefix_four_audit.py',
             'seven_boundary_prefix_counter.py', 'snaperz.py',
             'test_seven_prefix_four.py', 'seven_boundary_symbolic.py', 'seven_boundary_reset_rules.py',
             'seven_boundary_three_transfer.py', 'seven_channel_certificate.py', 'six_return_certificate.py',
             'five_cell_certificate.py', 'six_interval_counter.py', 'polynomial_interval_orbits.py',
             'affine_interval_orbits.py', 'four_cell_dynamics.py', 'binary_mass_retiming.py', 'five_cell_audit.py')
    dependencies = json.loads((directory/'results/seven-boundary-corner-transfers.json').read_text())['source_sha256']
    for name, digest in dependencies.items():
        require(hashlib.sha256((directory/name).read_bytes()).hexdigest() == digest, 'preceding counter source hash')
    files = sorted(set(files) | set(dependencies))
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in files},
                construction=construction, ordinary_rule_controls=len(pieces), binary_rule_controls=len(pieces),
                ranked_models=36, model_controls=dict(model_controls), ordinary_cycles=len(points),
                ordinary_work=dict(ordinary_work), binary_rule_work=dict(binary_work),
                resolved_examples=cycles, combined_mass64_census=dict(census),
                binary_separated_controls=separated, binary_examples=binary_examples,
                limitations=['Complete only for the seven-cell four-one-prefix family and its ordinary orbit phases.',
                             'No growing-width canonical period or subexponential counting bound follows.'])


if __name__ == '__main__':
    report = audit()
    Path('results/seven-prefix-four.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({key: value for key, value in report.items()
                      if key not in ('source_sha256', 'binary_examples', 'resolved_examples')}, indent=2))

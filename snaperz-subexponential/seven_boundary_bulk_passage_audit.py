"""Check complete bulk passages against ordinary sweeps and binary controls."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from five_cell_audit import reference_sweep, require
from seven_boundary_bulk import controllers
from seven_boundary_bulk_passage import passage
from seven_boundary_numeric import first_return as numeric_return


def ordinary_passage(b, a, c, work=None):
    source = (1, 1, b, 1, a, c, 1)
    state, elapsed, visits, returns, boundary = source, 0, 0, 0, 0
    work = Counter() if work is None else work
    while True:
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        elapsed += 1
        returns += state[0] == 1
        require(elapsed <= 3000000, 'ordinary bulk passage cap')
        if state[0] == state[1] == state[3] == state[6] == 1:
            boundary += 1
            event = 'cycle' if state == source else 'exit' if min(state[i] for i in (2, 4, 5)) < 64 else None
            if event:
                return dict(event=event, endpoint=state, elapsed=elapsed, terminal_visits=visits,
                            head_one_returns=returns, boundary_returns=boundary)


def binary_periodic_control(point):
    source, elapsed, visits, returns = point, 0, 0, 0
    for boundary in range(1, 13):
        step = numeric_return(*point)
        point = tuple(step['endpoint'][i] for i in (2, 4, 5))
        elapsed += step['elapsed']
        visits += step['terminal_visits']
        returns += step['head_one_returns']
        if point == source:
            return dict(event='cycle', endpoint=step['endpoint'], elapsed=elapsed,
                        terminal_visits=visits, head_one_returns=returns, boundary_returns=boundary)
    raise AssertionError('independent binary cycle control did not return')


def old_drift_control(point):
    b, a, c = point
    require(b % 4 == 2 and min(point) >= 64, 'old q drift domain')
    q, mass = (b+2)//4, b+a+c+4
    k = (a-64)//5+1
    return dict(event='exit', endpoint=(1, 1, b, 1, a-5*k, c+5*k, 1),
                elapsed=k*(q*(mass+12)+5), terminal_visits=5*q*k,
                head_one_returns=k*(8*q+2), boundary_returns=k)


def audit():
    reference, controls, events, work_summary = Counter(), Counter(), Counter(), Counter()
    ordinary_cases = 0
    for residues, program in controllers().items():
        for point in (tuple(64+r for r in residues),
                      tuple(96+r+4*i for i, r in enumerate(residues))):
            work = Counter()
            result = passage(*point, work)
            require(result == ordinary_passage(*point, reference), 'ordinary full bulk passage')
            ordinary_cases += 1
            events[result['event']] += 1
            for key, value in work.items():
                work_summary['maximum_'+key] = max(work_summary['maximum_'+key], value)
        point = tuple(128+r+4*(i+1)*2**1000 for i, r in enumerate(residues))
        work = Counter()
        result = passage(*point, work)
        require(work['explicit_boundary_returns'] <= 12, 'binary query operation bound')
        controls['all_residue_queries'] += 1
        controls['maximum_parameter_bits'] = max(controls['maximum_parameter_bits'], max(map(int.bit_length, point)))
        controls['maximum_elapsed_bits'] = max(controls['maximum_elapsed_bits'], result['elapsed'].bit_length())
        if not any(program.shift):
            require(result == binary_periodic_control(point), 'binary periodic numeric control')
            controls['periodic_numeric_controls'] += 1
        if residues[0] == 2:
            require(result == old_drift_control(point), 'old closed-form drift control')
            controls['old_drift_formula_controls'] += 1
    directory = Path(__file__).resolve().parent
    files = ('seven_boundary_bulk.py', 'seven_boundary_bulk_passage.py', 'seven_boundary_bulk_passage_audit.py',
             'test_seven_boundary_bulk_passage.py', 'seven_boundary_symbolic.py', 'seven_boundary_numeric.py',
             'seven_boundary_reset_rules.py', 'seven_boundary_drift_certificate.py', 'seven_boundary_certificate.py',
             'seven_channel_certificate.py', 'six_return_certificate.py', 'five_cell_certificate.py',
             'four_cell_dynamics.py', 'binary_mass_retiming.py', 'five_cell_audit.py')
    examples = [dict(parameters=point, result=passage(*point))
                for point in ((64, 68, 65), (100, 92, 96), (80, 84, 90), (66, 1000000, 70))]
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in files},
                ordinary_replays=ordinary_cases, events=dict(events), reference_work=dict(reference),
                query_work=dict(work_summary), binary_controls=dict(controls), examples=examples,
                limitations=['Exit means the first Q visit with a parameter below 64.',
                             'An exit result does not count the complete orbit.',
                             'The canonical growing-width problem remains open.'])


if __name__ == '__main__':
    report = audit()
    Path('results/seven-boundary-bulk-passages.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({key: value for key, value in report.items()
                      if key not in ('source_sha256', 'examples')}, indent=2))

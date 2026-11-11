"""Audit interval first-Sigma returns, including huge bulk repetitions."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from five_cell_audit import reference_sweep, require
from seven_boundary_bulk_passage import passage
from seven_boundary_numeric import first_return
from seven_boundary_section import chart, compile_chart, value


def numeric_return(point):
    step = first_return(*point)
    endpoint = tuple(step['endpoint'][i] for i in (2, 4, 5))
    result = dict(step, boundary_returns=1)
    if min(endpoint) >= 64:
        continuation = passage(*endpoint)
        require(continuation['event'] == 'exit', 'outside source cannot enter closed bulk cycle')
        result['endpoint'] = continuation['endpoint']
        for name in ('elapsed', 'terminal_visits', 'head_one_returns', 'boundary_returns'):
            result[name] += continuation[name]
    return result


def ordinary_return(point, work=None):
    state = (1, 1, point[0], 1, point[1], point[2], 1)
    work = Counter() if work is None else work
    elapsed = visits = returns = boundary = 0
    while True:
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        elapsed += 1
        returns += state[0] == 1
        require(elapsed <= 3000000, 'ordinary first-Sigma return cap')
        if state[0] == state[1] == state[3] == state[6] == 1:
            boundary += 1
            if min(state[i] for i in (2, 4, 5)) < 64:
                return dict(endpoint=state, elapsed=elapsed, terminal_visits=visits,
                            head_one_returns=returns, boundary_returns=boundary)


def compiled_return(point):
    small = [i for i, x in enumerate(point) if x < 64]
    require(len(small) == 1 and point[0] > 0, 'two-large positive-b source')
    large = [i for i in range(3) if i != small[0]]
    residue = point[large[0]] % 120
    parameter = point[large[0]] // 120
    pieces = compile_chart(sum(point)+4, small[0], point[small[0]], residue)
    return next(piece.apply(parameter) for piece in pieces
                if piece.domain[0] <= parameter <= piece.domain[1])


def ordinary_examples():
    for index in range(3):
        for small in (1 if index == 0 else 0, 3, 7, 59, 63):
            for large in (64, 65, 127):
                point = [large, 80, 80]
                point[index] = small
                if index == 0:
                    point[1] = large
                yield tuple(point)
    yield (66, 271, 59)


def audit():
    reports = []
    for mass in (10000, 2**1000+7):
        counts = Counter()
        for index in range(3):
            for small in range(1 if index == 0 else 0, 64):
                for residue in range(120):
                    pieces = compile_chart(mass, index, small, residue)
                    counts['charts'] += 1
                    counts['pieces'] += len(pieces)
                    counts['maximum_pieces'] = max(counts['maximum_pieces'], len(pieces))
                    _, source = chart(mass, index, small, residue)
                    for piece in pieces:
                        counts['maximum_weight_degree'] = max(counts['maximum_weight_degree'], max(len(p)-1 for p in piece.weights))
                        for parameter in sorted(set(piece.domain)):
                            answer = piece.apply(parameter)
                            counts['maximum_Q_return_bits'] = max(counts['maximum_Q_return_bits'], answer['boundary_returns'].bit_length())
                            counts['maximum_clock_bits'] = max(counts['maximum_clock_bits'], answer['elapsed'].bit_length())
                            if answer['boundary_returns'] > 1 or residue == 0:
                                point = tuple(value(x, parameter) for x in source)
                                require(answer == numeric_return(point), 'interval versus numeric Sigma return')
                                counts['numeric_controls'] += 1
                                counts['compressed_controls'] += answer['boundary_returns'] > 1
        reports.append(dict(mass_bits=mass.bit_length(), **counts))
        print(json.dumps(reports[-1]), flush=True)
    work, ordinary_cases = Counter(), 0
    for point in ordinary_examples():
        require(compiled_return(point) == ordinary_return(point, work), 'ordinary first-Sigma comparison')
        ordinary_cases += 1
    directory = Path(__file__).resolve().parent
    files = ('seven_boundary_section.py', 'seven_boundary_section_audit.py', 'test_seven_boundary_section.py',
             'seven_boundary_faces.py', 'seven_boundary_bulk.py', 'seven_boundary_bulk_passage.py',
             'seven_boundary_symbolic.py', 'seven_boundary_outer_transfer.py', 'seven_boundary_three_transfer.py',
             'seven_boundary_numeric.py', 'seven_boundary_reset_rules.py', 'seven_boundary_drift_certificate.py',
             'seven_boundary_certificate.py', 'seven_channel_certificate.py', 'six_return_certificate.py',
             'five_cell_certificate.py', 'four_cell_dynamics.py', 'binary_mass_retiming.py', 'five_cell_audit.py',
             'six_interval_counter.py', 'polynomial_interval_orbits.py')
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in files},
                complete_chart_constructions=reports, ordinary_replays=ordinary_cases, reference_work=dict(work),
                example=dict(source=(66, 9871, 59), result=compiled_return((66, 9871, 59))),
                limitations=['Only two-large Sigma source faces are compiled.',
                             'Corner targets are allowed, but their outgoing returns are missing.',
                             'No complete interval orbit model or canonical growing-width counter is claimed.'])


if __name__ == '__main__':
    report = audit()
    Path('results/seven-boundary-section.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({key: report[key] for key in ('ordinary_replays', 'reference_work', 'example')}, indent=2))

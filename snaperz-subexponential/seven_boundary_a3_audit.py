"""Ordinary first-Q-return and binary controls for every compiled a=3 rule."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from five_cell_audit import reference_sweep, require
from seven_boundary_a3_rules import compiled_rules
from seven_boundary_numeric import first_return as numeric_return
from seven_boundary_outer_transfer import certificate


def ordinary_return(b, c, work=None):
    state, elapsed, visits, returns = (1, 1, b, 1, 3, c, 1), 0, 0, 0
    work = Counter() if work is None else work
    while elapsed == 0 or not (state[0] == state[1] == state[3] == state[6] == 1):
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        elapsed += 1
        returns += state[0] == 1
        require(elapsed <= 2000000, 'ordinary a=3 first-return cap')
    return dict(endpoint=state, elapsed=elapsed, terminal_visits=visits, head_one_returns=returns)


def audit():
    groups, construction = compiled_rules()
    reference, binary, ordinary_cases, pieces_seen = Counter(), Counter(), 0, 0
    for pieces in groups.values():
        for piece in pieces:
            for offset in (0, 12):
                original = tuple(low + offset if high is None else low for low, high in piece.box)
                require(piece.apply(original) == ordinary_return(original[1], original[4], reference),
                        'ordinary first-return comparison')
                ordinary_cases += 1
            original = tuple(low + 12*2**1000 if high is None else low for low, high in piece.box)
            work = Counter()
            answer = numeric_return(original[1], 3, original[4], work)
            require(piece.apply(original) == answer, 'binary numeric-passage differential control')
            for key in ('operations', 'explicit_T_steps', 'wide_jumps', 'three_jumps', 'outer_jumps'):
                binary['maximum_'+key] = max(binary['maximum_'+key], work[key])
            binary['maximum_parameter_bits'] = max(binary['maximum_parameter_bits'], original[1].bit_length(), original[4].bit_length())
            binary['maximum_elapsed_bits'] = max(binary['maximum_elapsed_bits'], answer['elapsed'].bit_length())
            binary['cases'] += 1
            pieces_seen += 1
    examples = []
    for b, c in ((67, 20), (100003, 200000), (100007, 200000)):
        work = Counter()
        result = numeric_return(b, 3, c, work)
        examples.append(dict(b=b, c=c, result=result, operations=work['operations'], outer_jumps=work['outer_jumps']))
    directory = Path(__file__).resolve().parent
    files = ('seven_boundary_symbolic.py', 'seven_boundary_outer_transfer.py', 'seven_boundary_a3_rules.py',
             'seven_boundary_numeric.py', 'seven_boundary_reset_rules.py', 'seven_boundary_three_transfer.py',
             'seven_boundary_drift_certificate.py', 'seven_boundary_certificate.py', 'seven_channel_certificate.py',
             'six_return_certificate.py', 'five_cell_certificate.py', 'four_cell_dynamics.py',
             'binary_mass_retiming.py', 'five_cell_audit.py', 'test_seven_boundary_a3_rules.py',
             'test_seven_boundary_outer_transfer.py', 'seven_boundary_a3_audit.py')
    return dict(source_sha256={name: hashlib.sha256((directory / name).read_bytes()).hexdigest() for name in files},
                construction=construction, outer_certificate=certificate(), ordinary_replays=ordinary_cases,
                rules_exercised=pieces_seen, reference_work=dict(reference), binary_controls=dict(binary), examples=examples,
                limitations=['The a=3 source family is not invariant.',
                             'Binary controls execute proved jumps, not enormous ordinary cycles.',
                             'No complete seven-cell or canonical growing-width counter is claimed.'])


if __name__ == '__main__':
    report = audit()
    path = Path('results/seven-boundary-a3-rules.json')
    path.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({key: report[key] for key in ('construction', 'ordinary_replays', 'rules_exercised',
                                                  'reference_work', 'binary_controls')}, indent=2))

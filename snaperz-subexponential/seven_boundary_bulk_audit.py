"""Independent ordinary-sweep checks for the unbounded bulk return table."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from five_cell_audit import reference_sweep, require
from seven_boundary_bulk import compiled_rules, construction_report
from seven_boundary_numeric import first_return as numeric_return


def ordinary_return(b, a, c, work=None):
    state, elapsed, visits, returns = (1, 1, b, 1, a, c, 1), 0, 0, 0
    work = Counter() if work is None else work
    while elapsed == 0 or not (state[0] == state[1] == state[3] == state[6] == 1):
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        elapsed += 1
        returns += state[0] == 1
        require(elapsed <= 2000000, 'ordinary bulk first-return cap')
    return dict(endpoint=state, elapsed=elapsed, terminal_visits=visits, head_one_returns=returns)


def audit():
    reference, binary = Counter(), Counter()
    ordinary_cases = 0
    for residues, piece in compiled_rules()[0].items():
        for offsets in ((0, 0, 0), (4, 8, 12)):
            point = tuple(64+r+d for r, d in zip(residues, offsets))
            require(piece.apply((1, point[0], 1, point[1], point[2], 1))
                    == ordinary_return(*point, reference), 'ordinary bulk first-return comparison')
            ordinary_cases += 1
        point = tuple(64+r+4*(i+1)*2**1000 for i, r in enumerate(residues))
        work = Counter()
        answer = numeric_return(*point, work)
        require(piece.apply((1, point[0], 1, point[1], point[2], 1)) == answer,
                'bulk binary differential control')
        binary['cases'] += 1
        binary['maximum_operations'] = max(binary['maximum_operations'], work['operations'])
        binary['maximum_parameter_bits'] = max(binary['maximum_parameter_bits'], max(map(int.bit_length, point)))
        binary['maximum_elapsed_bits'] = max(binary['maximum_elapsed_bits'], answer['elapsed'].bit_length())
    directory = Path(__file__).resolve().parent
    files = ('seven_boundary_bulk.py', 'seven_boundary_bulk_audit.py', 'test_seven_boundary_bulk.py',
             'seven_boundary_symbolic.py', 'seven_boundary_numeric.py', 'seven_boundary_reset_rules.py',
             'seven_boundary_drift_certificate.py', 'seven_boundary_certificate.py',
             'seven_channel_certificate.py', 'six_return_certificate.py', 'five_cell_certificate.py',
             'four_cell_dynamics.py', 'binary_mass_retiming.py', 'five_cell_audit.py')
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in files},
                **construction_report(), ordinary_replays=ordinary_cases,
                reference_work=dict(reference), binary_controls=dict(binary),
                limitations=['The table covers Q(b,a,c) only when b,a,c>=64.',
                             'No growing-width canonical counter or period lower bound follows.'])


if __name__ == '__main__':
    report = audit()
    Path('results/seven-boundary-bulk.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({key: value for key, value in report.items()
                      if key not in ('source_sha256', 'residue_cycles')}, indent=2))

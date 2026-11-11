"""Ordinary and binary checks covering every compiled two-large face rule."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from five_cell_audit import require
from seven_boundary_bulk_audit import ordinary_return
from seven_boundary_faces import compiled_rules
from seven_boundary_numeric import first_return as numeric_return


def audit():
    groups, construction, families = compiled_rules()
    reference, binary, ordinary_cases = Counter(), Counter(), 0
    for pieces in groups.values():
        for piece in pieces:
            original = tuple(low for low, _ in piece.box)
            point = tuple(original[i] for i in (1, 3, 4))
            require(piece.apply(original) == ordinary_return(*point, reference), 'ordinary face first return')
            ordinary_cases += 1
            original = tuple(low+piece.modulus*2**1000 if high is None else low for low, high in piece.box)
            point = tuple(original[i] for i in (1, 3, 4))
            work = Counter()
            answer = numeric_return(*point, work)
            require(piece.apply(original) == answer, 'binary numerical-passage control')
            binary['cases'] += 1
            binary['maximum_operations'] = max(binary['maximum_operations'], work['operations'])
            binary['maximum_parameter_bits'] = max(binary['maximum_parameter_bits'], max(map(int.bit_length, point)))
            binary['maximum_elapsed_bits'] = max(binary['maximum_elapsed_bits'], answer['elapsed'].bit_length())
    directory = Path(__file__).resolve().parent
    files = ('seven_boundary_faces.py', 'seven_boundary_faces_audit.py', 'test_seven_boundary_faces.py',
             'seven_boundary_bulk.py', 'seven_boundary_bulk_audit.py', 'seven_boundary_symbolic.py',
             'seven_boundary_outer_transfer.py', 'seven_boundary_three_transfer.py', 'seven_boundary_numeric.py',
             'seven_boundary_reset_rules.py', 'seven_boundary_drift_certificate.py', 'seven_boundary_certificate.py',
             'seven_channel_certificate.py', 'six_return_certificate.py', 'five_cell_certificate.py',
             'four_cell_dynamics.py', 'binary_mass_retiming.py', 'five_cell_audit.py')
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in files},
                construction=construction, families=families, ordinary_replays=ordinary_cases,
                reference_work=dict(reference), binary_controls=dict(binary),
                limitations=['The domain requires b>=1 and at least two parameters >=64.',
                             'The domain is not invariant; corner targets with two small parameters occur.',
                             'This is a first-return counter, not a complete-period or growing-width counter.'])


if __name__ == '__main__':
    report = audit()
    Path('results/seven-boundary-faces.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({key: report[key] for key in ('construction', 'ordinary_replays', 'reference_work', 'binary_controls')}, indent=2))

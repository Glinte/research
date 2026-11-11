"""Certify and audit the threshold-18 extension of the interval counter."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from five_cell_audit import require
from seven_boundary_bulk import compiled_rules as bulk_rules, construction_report
from seven_boundary_bulk_audit import ordinary_return
from seven_boundary_faces import compiled_rules as face_rules
from seven_boundary_interval import FIELDS, count_until_corner
from seven_boundary_interval_audit import closed_family, numerical_count, ordinary_count
from seven_boundary_numeric import first_return
from seven_boundary_section import compile_chart


ORDINARY_CASES = ((18, 2, 20), (18, 2, 40), (19, 3, 30), (20, 17, 19),
                  (4, 20, 24), (18, 18, 18), (19, 20, 21), (18, 17, 19),
                  (20, 7, 25), (21, 7, 24), (18, 0, 24), (1, 24, 24), (40, 19, 1))
EXTENDED_CASES = ((66, 9871, 59), (67, 3, 926), (5001, 3, 4992), (9924, 11, 61))


def certificate():
    old, _ = bulk_rules(64)
    new, _ = bulk_rules(18)
    for residue, rule in new.items():
        require(all(getattr(rule, name) == getattr(old[residue], name)
                    for name in ('tail', 'clock', 'visits', 'returns')), 'unchanged bulk polynomial identity')
    groups, work, families = face_rules(18)
    return dict(bulk=construction_report(18), faces=work, families=families,
                maximum_source_group=max(map(len, groups.values())))


def audit():
    proof = certificate()
    reference, binary = Counter(), Counter()
    for pieces in face_rules(18)[0].values():
        for piece in pieces:
            original = tuple(low for low, _ in piece.box)
            point = tuple(original[i] for i in (1, 3, 4))
            require(piece.apply(original) == ordinary_return(*point, reference), 'ordinary threshold-18 face return')
            original = tuple(low+piece.modulus*2**1000 if high is None else low for low, high in piece.box)
            point = tuple(original[i] for i in (1, 3, 4))
            answer = first_return(*point, thin_lower=2)
            require(piece.apply(original) == answer, 'binary threshold-18 face control')
            binary['face_controls'] += 1
            binary['maximum_parameter_bits'] = max(binary['maximum_parameter_bits'], max(map(int.bit_length, point)))
            binary['maximum_clock_bits'] = max(binary['maximum_clock_bits'], answer['elapsed'].bit_length())
    ordinary_work, ordinary_events = Counter(), Counter()
    for point in ORDINARY_CASES:
        answer = count_until_corner(*point, bound=18)
        require(answer == ordinary_count(point, ordinary_work, bound=18), 'ordinary threshold-18 count')
        ordinary_events[answer['event']] += 1
    exhaustive, mass = Counter(), 64
    for b in range(1, mass-3):
        for a in range(mass-3-b):
            point = (b, a, mass-4-b-a)
            if sum(x >= 18 for x in point) < 2:
                continue
            answer = count_until_corner(*point, bound=18)
            require(answer == numerical_count(point, bound=18), 'complete threshold-18 mass slice')
            exhaustive['sources'] += 1
            exhaustive[answer['event']] += 1
    charts = []
    for mass in (1000, 2**500+7):
        work = Counter()
        for index in range(3):
            for small in range(1 if index == 0 else 0, 18):
                for residue in range(120):
                    pieces = compile_chart(mass, index, small, residue, bound=18)
                    work['charts'] += 1
                    work['pieces'] += len(pieces)
                    work['maximum_pieces'] = max(work['maximum_pieces'], len(pieces))
        charts.append(dict(mass_bits=mass.bit_length(), **work))
    examples = []
    for point in EXTENDED_CASES:
        work = Counter()
        answer = count_until_corner(*point, work, bound=18)
        require(answer == numerical_count(point, bound=18), 'extended first-corner/cycle comparison')
        examples.append(dict(source=point, result=answer, charts=work['compiled_charts'], rounds=work['rounds']))
    q, s = 2**200+17, 2**300+25
    for r in (2, 3):
        for j in (0, s//2):
            point, expected = closed_family(q, s, r, j)
            expected['sigma_visits'] = 7 if r == 2 else 6
            require(count_until_corner(*point, bound=18) == expected, 'threshold-18 binary closed family')
            binary['closed_family_controls'] += 1
    previous = count_until_corner(*EXTENDED_CASES[2])
    endpoint = tuple(previous['endpoint'][i] for i in (2, 4, 5))
    continuation = count_until_corner(*endpoint, bound=18)
    extended = count_until_corner(*EXTENDED_CASES[2], bound=18)
    require(extended['endpoint'] == continuation['endpoint'], 'cross-threshold endpoint')
    for field in FIELDS[:4]:
        require(extended[field] == previous[field]+continuation[field], 'cross-threshold additive count')
    directory = Path(__file__).resolve().parent
    files = ('seven_boundary_bulk.py', 'seven_boundary_bulk_passage.py', 'seven_boundary_faces.py',
             'seven_boundary_section.py', 'seven_boundary_interval.py', 'seven_boundary_symbolic.py',
             'seven_boundary_numeric.py', 'seven_boundary_outer_transfer.py', 'seven_boundary_three_transfer.py',
             'seven_boundary_thin_transfer.py', 'seven_boundary_reset_rules.py', 'seven_boundary_drift_certificate.py',
             'seven_boundary_certificate.py', 'seven_channel_certificate.py', 'six_return_certificate.py',
             'five_cell_certificate.py', 'four_cell_dynamics.py', 'binary_mass_retiming.py', 'five_cell_audit.py',
             'six_interval_counter.py', 'polynomial_interval_orbits.py', 'affine_interval_orbits.py',
             'seven_boundary_interval_audit.py', 'seven_boundary_bulk_audit.py',
             'seven_boundary_threshold_audit.py', 'test_seven_boundary_threshold.py')
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in files},
                certificate=proof, face_ordinary_replays=proof['faces']['rules'], face_reference_work=dict(reference),
                ordinary_counter_replays=len(ORDINARY_CASES), ordinary_events=dict(ordinary_events),
                ordinary_counter_work=dict(ordinary_work), exhaustive_control=dict(mass=64, **exhaustive),
                complete_charts=charts, binary_controls=dict(binary), examples=examples,
                limitations=['Threshold 18 is sufficient; no minimality claim is made.',
                             'Outgoing returns from corners with two parameters below 18 remain unresolved.',
                             'No growing-width canonical bound is claimed.'])


if __name__ == '__main__':
    report = audit()
    Path('results/seven-boundary-threshold.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({key: report[key] for key in ('face_ordinary_replays', 'face_reference_work',
                                                  'ordinary_counter_replays', 'ordinary_events',
                                                  'ordinary_counter_work', 'exhaustive_control',
                                                  'complete_charts', 'binary_controls', 'examples')}, indent=2))

"""Independent sweep/Q-walk controls for certified corner continuation."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from five_cell_audit import reference_sweep, require
from seven_boundary_bulk_audit import ordinary_return
from seven_boundary_corner_counter import (CORNER_BOUND, compile_profile, corner_return,
                                          count, is_corner, profile)
from seven_boundary_interval import FIELDS, physical
from seven_boundary_interval_audit import closed_family
from seven_boundary_numeric import first_return


ORDINARY_CASES = ((1, 1, 1), (18, 2, 20), (18, 2, 40), (19, 3, 30),
                  (20, 17, 19), (4, 20, 24), (18, 18, 18), (20, 7, 25),
                  (21, 7, 24), (18, 0, 24), (40, 19, 1),
                  (100, 12, 12), (101, 12, 12), (102, 12, 12), (103, 12, 12))


def unresolved(point, proofs=None, *, three_lower=12, extra_transfers=False):
    if not is_corner(point):
        return False
    source = profile(point, modulus=36 if extra_transfers else 12)
    proof = compile_profile(source, three_lower, extra_transfers)
    if proofs is not None:
        proofs[source] = proof
    return proof.unfinished is not None


def reference_count(point, work=None, *, ordinary=False, proofs=None, cap=2000000, three_lower=12, extra_transfers=False):
    """Walk every ordinary sweep or every Q return; never jump corner edges."""
    root = tuple(point)
    state = physical(root)
    totals = dict.fromkeys(FIELDS, 0)
    work = Counter() if work is None else work
    if unresolved(root, proofs, three_lower=three_lower, extra_transfers=extra_transfers):
        return dict(event='exit', endpoint=state, **totals)
    for _ in range(cap):
        if ordinary:
            totals['terminal_visits'] += state[-1] == 1
            state = reference_sweep(state, work)
            totals['elapsed'] += 1
            totals['head_one_returns'] += state[0] == 1
            if not (state[0] == state[1] == state[3] == state[6] == 1):
                continue
        else:
            step = first_return(*point, work, thin_lower=2, three_lower=three_lower, extra_transfers=extra_transfers)
            for field in FIELDS[:3]:
                totals[field] += step[field]
            state = step['endpoint']
        point = tuple(state[i] for i in (2, 4, 5))
        totals['boundary_returns'] += 1
        totals['sigma_visits'] += min(point) < 18
        if point == root:
            return dict(event='cycle', endpoint=state, **totals)
        if unresolved(point, proofs, three_lower=three_lower, extra_transfers=extra_transfers):
            return dict(event='exit', endpoint=state, **totals)
    raise AssertionError('independent reference cap exceeded; no answer')


def corner_path(point, proofs, *, three_lower=12, extra_transfers=False):
    root = tuple(point)
    path = []
    for _ in range(CORNER_BOUND):
        if unresolved(point, proofs, three_lower=three_lower, extra_transfers=extra_transfers):
            return path, 'exit'
        answer = corner_return(point, three_lower=three_lower, extra_transfers=extra_transfers)
        path.append(dict(source=point, result=answer))
        point = tuple(answer['endpoint'][i] for i in (2, 4, 5))
        if point == root:
            return path, 'cycle'
    raise AssertionError('corner path exceeded finite state bound')


def audit():
    proofs, ordinary_work, events = {}, Counter(), Counter()
    for point in ORDINARY_CASES:
        answer = count(*point)
        require(answer == reference_count(point, ordinary_work, ordinary=True, proofs=proofs),
                'independent ordinary corner continuation')
        events[answer['event']] += 1
    print('ordinary controls complete', flush=True)

    census, mass = Counter(), 64
    for b in range(1, mass-3):
        for a in range(mass-3-b):
            point = b, a, mass-4-b-a
            work = Counter()
            answer = count(*point, work)
            require(answer == reference_count(point, proofs=proofs), 'complete mass-64 Q source slice')
            census['sources'] += 1
            census[answer['event']] += 1
            census['zero_time_exits'] += answer['event'] == 'exit' and answer['elapsed'] == 0
            census['maximum_corner_returns'] = max(census['maximum_corner_returns'], work['corner_returns'])
        if b % 10 == 0:
            print('census', b, dict(census), flush=True)

    examples, path_proofs = [], {}
    for point in ((9972, 12, 12), (5001, 3, 4992)):
        work = Counter()
        answer = count(*point, work)
        require(answer == reference_count(point, proofs=proofs), 'independent long Q-cycle replay')
        examples.append(dict(source=point, result=answer, construction=dict(work)))
    path, event = corner_path((9972, 12, 12), path_proofs)
    require(event == 'cycle' and len(path) == 24, 'long orbit corner closure')
    proofs.update(path_proofs)

    face_work, native = Counter(), Counter()
    for proof in proofs.values():
        if proof.unfinished is not None:
            native['unfinished_profiles'] += 1
            continue
        native['certified_profiles'] += 1
        native['rules'] += len(proof.pieces)
        for key, value in proof.work.items():
            native[key] = max(native[key], value) if key.startswith('maximum_') else native[key]+value
        for piece in proof.pieces:
            original = tuple(low for low, _ in piece.box)
            point = tuple(original[i] for i in (1, 3, 4))
            require(piece.apply(original) == ordinary_return(*point, face_work), 'native corner rule ordinary control')
            native['ordinary_rule_controls'] += 1
            original = tuple(low+piece.modulus*2**1000 if high is None else low for low, high in piece.box)
            point = tuple(original[i] for i in (1, 3, 4))
            require(piece.apply(original) == first_return(*point, thin_lower=2), 'native corner rule binary control')
            native['binary_rule_controls'] += 1
    print('native rule controls complete', dict(native), flush=True)

    large = 9972+120*2**1000
    point, work = (large, 12, 12), Counter()
    answer = count(*point, work)
    require(answer['event'] == 'cycle', 'binary corner cycle completion')
    binary_proofs = {}
    binary_path, event = corner_path(point, binary_proofs)
    require(event == 'cycle' and len(binary_path) == 24, 'binary corner path closure')
    require(set(binary_proofs) == set(path_proofs), 'binary uses the same unbounded corner profiles')
    for field in FIELDS:
        require(answer[field] == sum(edge['result'][field] for edge in binary_path), 'binary corner edge sum')
    entrance = (5001+60*2**1000, 3, 4992+60*2**1000)
    phase = count(*entrance)
    require(phase['event'] == 'cycle' and all(phase[field] == answer[field] for field in FIELDS),
            'binary full-period entrance transport')
    binary = dict(parameter_bits=large.bit_length(), clock_bits=answer['elapsed'].bit_length(),
                  Q_return_bits=answer['boundary_returns'].bit_length(), corner_returns=len(binary_path),
                  construction=dict(work), evidence='certified corner edges and phase transport; not an ordinary orbit replay')
    for r in (2, 3):
        for j in (0, (2**300+25)//2):
            source, expected = closed_family(2**200+17, 2**300+25, r, j)
            expected['sigma_visits'] = 7 if r == 2 else 6
            require(count(*source) == expected, 'independent binary closed-family formula')

    directory = Path(__file__).resolve().parent
    files = set(json.loads((directory/'results/seven-boundary-threshold.json').read_text())['source_sha256'])
    files.update(('seven_boundary_corner_counter.py', 'seven_boundary_corner_audit.py', 'test_seven_boundary_corner.py'))
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in sorted(files)},
                ordinary_replays=len(ORDINARY_CASES), ordinary_events=dict(events), ordinary_work=dict(ordinary_work),
                exhaustive_control=dict(mass=mass, **census), native_certificates=dict(native),
                native_reference_work=dict(face_work), examples=examples, corner_path=path,
                binary_control=binary, independent_binary_closed_families=4,
                limitations=['An exit is the exact first uncertified corner and can occur at time zero.',
                             'Native construction failure proves no counting lower bound.',
                             'Not all corner profiles are certified; growing-width canonical counting remains open.'])


if __name__ == '__main__':
    report = audit()
    Path('results/seven-boundary-corners.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({key: report[key] for key in ('ordinary_replays', 'ordinary_events', 'ordinary_work',
                                                  'exhaustive_control', 'native_certificates',
                                                  'native_reference_work', 'binary_control')}, indent=2))

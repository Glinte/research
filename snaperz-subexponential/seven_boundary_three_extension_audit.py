"""Verify the C>=0 transfer and its effect on complete corner counting."""

from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path

from five_cell_audit import reference_sweep, require
from seven_boundary_bulk_audit import ordinary_return
from seven_boundary_corner_audit import ORDINARY_CASES, reference_count
from seven_boundary_corner_counter import compile_profile, count, profile
from seven_boundary_interval import FIELDS
from seven_boundary_numeric import first_return
from seven_boundary_three_transfer import transfer, verify_certificate


def ordinary_transfer(u, a, c, head_returns, work=None):
    state = (1, 1, u, 2, 2, a, c)
    work = Counter() if work is None else work
    elapsed = visits = returns = 0
    while returns < head_returns:
        require(not (state[0] == state[1] == state[3] == state[6] == 1), 'transfer Q avoidance')
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        elapsed += 1
        returns += state[0] == 1
        require(elapsed <= 100000, 'ordinary transfer control cap')
    return dict(endpoint=state, elapsed=elapsed, terminal_visits=visits, head_one_returns=returns)


def audit():
    certificate = verify_certificate(c_lower=0)
    transfer_work, transfer_cases = Counter(), Counter()
    for u, a, c in product((7, 8, 11), (10, 11, 12), (0, 1, 2, 3, 6, 11, 12)):
        expected = dict(endpoint=(1, 1, u+3, 2, 2, a-3, c), elapsed=2*(u+a+c+6)+21,
                        terminal_visits=15, head_one_returns=16)
        require(ordinary_transfer(u, a, c, 16, transfer_work) == expected, 'primitive transfer control')
        transfer_cases['primitive'] += 1
    for u, a, c in product((7, 11), (10, 11, 12, 23, 80), (0, 1, 2, 3, 6, 11, 12)):
        answer = transfer(u, a, c, c_lower=0)
        require(ordinary_transfer(u, a, c, answer['head_one_returns'], transfer_work) == answer,
                'summed transfer control')
        transfer_cases['summed'] += 1

    families = []
    for c in (6, 10):
        work = Counter()
        for residue in range(12):
            proof = compile_profile(profile((24+residue, 3, c)), 0)
            require(proof.unfinished is None, 'complete newly supported residue ray')
            work['residue_domains'] += 1
            work['rules'] += len(proof.pieces)
            for key, value in proof.work.items():
                work[key] = max(work[key], value) if key.startswith('maximum_') else work[key]+value
        families.append(dict(c=c, **work))

    ordinary_work, events, proofs = Counter(), Counter(), {}
    for point in ORDINARY_CASES:
        answer = count(*point, three_lower=0)
        require(answer == reference_count(point, ordinary_work, ordinary=True, proofs=proofs, three_lower=0),
                'ordinary extended corner count')
        events[answer['event']] += 1
    print('transfer and ordinary counter controls complete', flush=True)

    census, mass = Counter(), 64
    for b in range(1, mass-3):
        for a in range(mass-3-b):
            point = b, a, mass-4-b-a
            work = Counter()
            answer = count(*point, work, three_lower=0)
            require(answer == reference_count(point, proofs=proofs, three_lower=0), 'extended complete mass slice')
            previous = count(*point)
            census['sources'] += 1
            census[answer['event']] += 1
            census['zero_time_exits'] += answer['event'] == 'exit' and answer['elapsed'] == 0
            census['maximum_corner_returns'] = max(census['maximum_corner_returns'], work['corner_returns'])
            if previous['event'] == answer['event'] == 'cycle':
                require(previous == answer, 'completed periods independent of transfer guard')
                census['retained_cycles'] += 1
            elif previous['event'] == 'exit' and answer['event'] == 'cycle':
                census['new_cycles'] += 1
            elif previous['event'] == 'cycle' and answer['event'] == 'exit':
                census['lost_cycles'] += 1
        if b % 10 == 0:
            print('census', b, dict(census), flush=True)

    native, native_work = Counter(), Counter()
    for proof in proofs.values():
        if proof.unfinished is not None:
            native['unfinished_profiles'] += 1
            continue
        native['certified_profiles'] += 1
        native['rules'] += len(proof.pieces)
        for key, value in proof.work.items():
            native[key] = max(native[key], value) if key.startswith('maximum_') else native[key]+value
        for piece in proof.pieces:
            for name in ('clock', 'visits', 'returns'):
                native['maximum_'+name+'_degree'] = max(native['maximum_'+name+'_degree'],
                                                       max(map(len, getattr(piece, name)), default=0))
            original = tuple(low for low, _ in piece.box)
            point = tuple(original[i] for i in (1, 3, 4))
            require(piece.apply(original) == ordinary_return(*point, native_work), 'extended native ordinary control')
            native['ordinary_controls'] += 1
            original = tuple(low+12*2**1000 if high is None else low for low, high in piece.box)
            point = tuple(original[i] for i in (1, 3, 4))
            require(piece.apply(original) == first_return(*point, thin_lower=2, three_lower=0),
                    'extended native binary control')
            native['binary_controls'] += 1

    examples = []
    for point in ((19, 3, 30), (21, 7, 24), (43, 3, 6), (39, 3, 10), (5001, 3, 4992)):
        answer = count(*point, three_lower=0)
        require(answer == reference_count(point, three_lower=0), 'example independent Q walk')
        examples.append(dict(source=point, result=answer))
    point = (9972+120*2**1000, 12, 12)
    work = Counter()
    answer = count(*point, work, three_lower=0)
    previous = count(*point)
    require(answer == previous and answer['event'] == 'cycle', 'binary period preserved across guards')
    phase = count(5001+60*2**1000, 3, 4992+60*2**1000, three_lower=0)
    require(phase['event'] == 'cycle' and all(answer[name] == phase[name] for name in FIELDS),
            'binary phase transport')
    binary = dict(parameter_bits=max(map(int.bit_length, point)), clock_bits=answer['elapsed'].bit_length(),
                  construction=dict(work), evidence='guard and phase consistency; not an ordinary orbit replay')

    directory = Path(__file__).resolve().parent
    files = set(json.loads((directory/'results/seven-boundary-corners.json').read_text())['source_sha256'])
    files.update(('seven_boundary_three_extension_audit.py', 'test_seven_boundary_three_extension.py'))
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in sorted(files)},
                certificate=certificate, transfer_controls=dict(transfer_cases), transfer_work=dict(transfer_work),
                families=families, ordinary_replays=len(ORDINARY_CASES), ordinary_events=dict(events),
                ordinary_work=dict(ordinary_work), exhaustive_control=dict(mass=mass, **census),
                native_certificates=dict(native), native_reference_work=dict(native_work), examples=examples,
                binary_control=binary, limitations=['The remaining corner exits are explicit incomplete answers.',
                                                  'No growing-width canonical counting bound follows.'])


if __name__ == '__main__':
    report = audit()
    Path('results/seven-boundary-three-extension.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({key: report[key] for key in ('certificate', 'transfer_controls', 'transfer_work',
                                                  'families', 'ordinary_replays', 'ordinary_events',
                                                  'ordinary_work', 'exhaustive_control', 'native_certificates',
                                                  'native_reference_work', 'binary_control')}, indent=2))

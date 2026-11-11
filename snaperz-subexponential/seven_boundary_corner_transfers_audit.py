"""Independent checks for four corner passages and their full-period gains."""

from collections import Counter
import hashlib
from itertools import product
import json
from math import lcm
from pathlib import Path

from five_cell_audit import reference_sweep, require
from seven_boundary_bulk_audit import ordinary_return
from seven_boundary_corner_audit import ORDINARY_CASES, reference_count
from seven_boundary_corner_counter import compile_profile, count, profile
from seven_boundary_corner_transfers import four_unit_transfer, six_unit_transfer, front_transfer, verify_certificates
from seven_boundary_numeric import first_return


OPTIONS = dict(three_lower=0, extra_transfers=True)


def independent_separated_counts(c):
    # Direct product-cycle arithmetic, independent of native polynomials.
    period = lcm(6, c+1)
    return dict(endpoint=(1, 1, 1, 1, 0, c, 1), elapsed=period,
                terminal_visits=period//(c+1), head_one_returns=period//3)


def ordinary_passage(source, head_returns, work=None):
    state = source
    elapsed = visits = returns = 0
    work = Counter() if work is None else work
    while returns < head_returns:
        require(not (state[0] == state[1] == state[3] == state[6] == 1), 'extra transfer Q avoidance')
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        elapsed += 1
        returns += state[0] == 1
        require(elapsed <= 100000, 'ordinary passage control cap')
    return dict(endpoint=state, elapsed=elapsed, terminal_visits=visits, head_one_returns=returns)


def audit():
    certificates = verify_certificates()
    transfer_work, controls = Counter(), Counter()
    for u, a, d in product((2, 3, 7), (2, 3), range(4, 36)):
        answer = four_unit_transfer(u, a, d)
        require(answer == ordinary_passage((1, 1, u, 1, a, 1, d), answer['head_one_returns'], transfer_work),
                'summed four-unit transfer')
        controls['four_unit'] += 1
    for u, a in product(range(9, 49), (3, 4, 10)):
        answer = six_unit_transfer(u, a)
        require(answer == ordinary_passage((1, 1, u, 3, a, 1, 0), answer['head_one_returns'], transfer_work),
                'summed six-unit transfer')
        controls['six_unit'] += 1
    for kind in (1, 2):
        for u, d in product((9, 10, 30), range(13 if kind == 1 else 10, 51)):
            answer = front_transfer(u, d, kind)
            require(answer == ordinary_passage((1, u, 0, kind, 3, 1, d), answer['head_one_returns'], transfer_work),
                    'summed front transfer')
            controls['front_'+str(kind)] += 1

    proofs, ordinary_work, events = {}, Counter(), Counter()
    cases = ORDINARY_CASES+((100, 2, 4), (100, 2, 1))
    for point in cases:
        answer = count(*point, **OPTIONS)
        require(answer == reference_count(point, ordinary_work, ordinary=True, proofs=proofs, **OPTIONS),
                'ordinary extra-transfer corner count')
        events[answer['event']] += 1
    print('transfer and ordinary controls complete', flush=True)

    census, mass = Counter(), 64
    for b in range(1, mass-3):
        for a in range(mass-3-b):
            point = b, a, mass-4-b-a
            work = Counter()
            answer = count(*point, work, **OPTIONS)
            require(answer == reference_count(point, proofs=proofs, **OPTIONS), 'extra-transfer full mass slice')
            previous = count(*point, three_lower=0)
            census['sources'] += 1
            census[answer['event']] += 1
            census['zero_time_exits'] += answer['event'] == 'exit' and answer['elapsed'] == 0
            census['maximum_corner_returns'] = max(census['maximum_corner_returns'], work['corner_returns'])
            if previous['event'] == answer['event'] == 'cycle':
                require(answer == previous, 'retained complete period')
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
            original = tuple(low for low, _ in piece.box)
            point = tuple(original[i] for i in (1, 3, 4))
            require(piece.apply(original) == ordinary_return(*point, native_work), 'native extra-transfer ordinary control')
            native['ordinary_controls'] += 1
            original = tuple(low+piece.modulus*2**1000 if high is None else low for low, high in piece.box)
            point = tuple(original[i] for i in (1, 3, 4))
            reference = (independent_separated_counts(point[2]) if point[:2] == (1, 0)
                         else first_return(*point, thin_lower=2, **OPTIONS))
            require(piece.apply(original) == reference,
                    'native extra-transfer binary control')
            native['binary_controls'] += 1
            native['binary_product_formula_controls'] += point[:2] == (1, 0)

    families = []
    for c in (1, 4):
        family = Counter()
        for residue in range(36):
            proof = compile_profile(profile((36+residue, 2, c), modulus=36), 0, True)
            require(proof.unfinished is None, 'complete Q(b,2,c) residue ray')
            family['residue_domains'] += 1
            family['rules'] += len(proof.pieces)
            for key, value in proof.work.items():
                family[key] = max(family[key], value) if key.startswith('maximum_') else family[key]+value
        families.append(dict(c=c, **family))

    examples = []
    for point in ((1000000, 2, 1), (1000000, 2, 4), (100+360*2**1000, 2, 1),
                  (100+360*2**1000, 2, 4), (5001, 3, 4992)):
        work = Counter()
        answer = count(*point, work, **OPTIONS)
        require(answer == reference_count(point, **OPTIONS), 'complete numerical Q replay')
        examples.append(dict(source=point, result=answer, construction=dict(work),
                             evidence='every Q return replayed numerically using certified arithmetic transfers'))
    directory = Path(__file__).resolve().parent
    files = set(json.loads((directory/'results/seven-boundary-three-extension.json').read_text())['source_sha256'])
    files.update(('seven_boundary_corner_transfers.py', 'seven_boundary_corner_transfers_audit.py',
                  'test_seven_boundary_corner_transfers.py', 'seven_boundary_separated.py',
                  'test_seven_boundary_separated.py'))
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in sorted(files)},
                certificates=certificates, transfer_controls=dict(controls), transfer_work=dict(transfer_work),
                ordinary_replays=len(cases), ordinary_events=dict(events), ordinary_work=dict(ordinary_work),
                exhaustive_control=dict(mass=mass, **census), native_certificates=dict(native),
                native_reference_work=dict(native_work), families=families, examples=examples,
                limitations=['Uncertified profiles still produce exact stopped passages, possibly at time zero.',
                             'No full seven-cell classification or growing-width canonical bound is established.'])


if __name__ == '__main__':
    report = audit()
    Path('results/seven-boundary-corner-transfers.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({key: report[key] for key in ('transfer_controls', 'transfer_work', 'ordinary_replays',
                                                  'ordinary_events', 'ordinary_work', 'exhaustive_control',
                                                  'native_certificates', 'native_reference_work',
                                                  'families')}, indent=2))

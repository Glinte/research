"""Complete finite certificates for three-state canonical filter survivors."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from balanced_block_filters import DeterministicAutomaton
from canonical_anchor_filters import (
    BlockProfile, anchor_certificate, construct_anchor_survivor,
    lift_three_state_certificate, verify_anchor_certificate,
)
from joint_sector_filters import joint_certificate, sector_root_states
from local_score_obstruction import sector


def exhaustive_three_state_certificate():
    alphabet = list(sector_root_states(8))
    rows, histogram, anchors = [], Counter(), Counter()
    certificate_digest = sha256()
    checked = literal = resolved = 0
    for size in range(1, 4):
        maps = list(product(range(size), repeat=size))
        for zero_index, zero in enumerate(maps):
            for one_index, one in enumerate(maps):
                model = DeterministicAutomaton(zero, one)
                profile = BlockProfile(model, 8)
                direct = [[0]*size for _ in range(size)]
                for block in alphabet:
                    for start in range(size):
                        direct[start][model.read(block, start)] += 1
                assert direct == profile.matrix
                old_inconclusive = joint_certificate(model, 8)['status'] == 'inconclusive'
                fixed_word, anchor_word, loop_word = '', '', ''
                for width in range(20, 68, 2):
                    record = anchor_certificate(model, width)
                    proof = verify_anchor_certificate(record)
                    assert proof['fixed_blocks'] <= 2
                    checked += 1
                    histogram[proof['fixed_blocks']] += 1
                    anchors[record['anchor']] += 1
                    fixed_word += str(proof['fixed_blocks'])
                    anchor_word += 'O' if record['anchor'] == 'ones' else 'Z'
                    loop_word += str(proof['loop_length'])
                    certificate_digest.update(json.dumps(record, sort_keys=True, separators=(',', ':')).encode())
                    certificate_digest.update(b'\n')
                    middle = [alphabet[(j+zero_index+one_index) % 8] for j in range(record['free_blocks'])]
                    witness = construct_anchor_survivor(record, middle)
                    x = witness['source']
                    assert len(x) == width and sector(x) == 0
                    assert model.read(x) == record['anchor_final_state']
                    literal += 1
                    if width == 20:
                        lifted = lift_three_state_certificate(record, width+480)
                        verify_anchor_certificate(lifted)
                if old_inconclusive:
                    resolved += 1
                rows.append([size, zero_index, one_index, fixed_word, anchor_word, loop_word])
    assert checked == 746*24 and resolved == 54
    return {'status': 'complete', 'transition_pairs': 746, 'widths': list(range(20, 68, 2)),
            'certificates_verified': checked, 'literal_witnesses_checked': literal,
            'fixed_block_histogram': dict(sorted(histogram.items())), 'anchor_histogram': dict(anchors),
            'previously_inconclusive_models_resolved': resolved,
            'certificate_stream_sha256': certificate_digest.hexdigest(),
            'row_fields': ['states', 'zero_table_index', 'one_table_index', 'fixed_blocks_by_width',
                           'anchor_by_width_O_or_Z', 'loop_length_by_width'],
            'table_order': 'lexicographic product(range(states), repeat=states); initial state zero',
            'rows': rows, 'width_lift': 48, 'maximum_fixed_blocks': max(histogram),
            'all_width_claim': 'every even n>=20 retains at least 8^(floor((n-4)/8)-2) states',
            'canonical_orbit_sweeps': 0, 'erasure_sweeps': 0}


def large_symbolic_control():
    model = DeterministicAutomaton((1, 2, 0, 3, 4), (1, 2, 3, 4, 0))
    record = anchor_certificate(model, 1000000, 204)
    verification = verify_anchor_certificate(record)
    profile = BlockProfile(model, 204)
    witnesses = []
    for start in range(model.size):
        for target in profile.support[start]:
            block = profile.witness(start, target)
            assert model.read(block, start) == target
            witnesses.append({'start': start, 'target': target, 'block': block})
    return {'certificate': record, 'verification': verification, 'transition_witnesses': witnesses,
            'blocks_enumerated': 0, 'canonical_orbit_sweeps': 0}


def main():
    result = {'three_state_theorem': exhaustive_three_state_certificate(),
              'large_symbolic_control': large_symbolic_control()}
    directory = Path(__file__).parent
    names = ['canonical_anchor_filters.py', 'canonical_anchor_filter_audit.py',
             'balanced_block_filters.py', 'joint_sector_filters.py', 'local_score_obstruction.py']
    result['source_sha256'] = {name: sha256((directory/name).read_bytes()).hexdigest() for name in names}
    target = directory/'results'/'canonical-anchor-filter-obstruction.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    theorem = result['three_state_theorem']
    print(json.dumps({'saved': str(target),
                      'certificates_verified': theorem['certificates_verified'],
                      'fixed_block_histogram': theorem['fixed_block_histogram'],
                      'anchor_histogram': theorem['anchor_histogram'],
                      'previously_inconclusive_models_resolved': theorem['previously_inconclusive_models_resolved'],
                      'large_symbolic_verification': result['large_symbolic_control']['verification']}, indent=2))


if __name__ == '__main__':
    main()

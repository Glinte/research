"""Reproduce the finite prefix proof, section clocks, and DFA counts."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import random

from balanced_block_filter_audit import deterministic_sector_model
from canonical_membership import normalize_to_section, suspension_size
from joint_counter_collisions import construct_member
from section_prefix_recognizer import (
    compile_section_automaton, construct_filtered_member, filtered_family_count,
    prefix_certificate, section_membership, section_prefix_clock,
    verify_prefix_certificate, verify_section_automaton,
)
from snaperz import states, sweep


def dyck_language_counts(model, accepted, max_width=48):
    """Independent binary Dyck DP; no physical state or orbit enumeration."""
    current = {(0, model.start): 1}
    rows, terminal, visited, transitions = [], {}, 0, 0
    for step in range(2*max_width+1):
        visited += len(current)
        if step % 2 == 0:
            width = step//2
            total = sum(v for (h, s), v in current.items() if h == 0 and s in accepted)
            ending_one = terminal.get(width, 0)
            expected = suspension_size(width, 16) if width >= 17 else 0
            expected_terminal = (suspension_size(width-1, 16) if width >= 18
                                 else 436 if width == 17 else 0)
            assert total == expected and ending_one == expected_terminal
            rows.append({'width': width, 'accepted': total, 'terminal_one': ending_one})
            terminal[width+1] = sum(v for (h, s), v in current.items()
                                   if h == 0 and model.zero[model.one[s]] in accepted)
        if step == 2*max_width:
            break
        following = defaultdict(int)
        for (h, s), value in current.items():
            if h:
                following[h-1, model.zero[s]] += value
                transitions += 1
            if (step+h)//2 < max_width:
                following[h+1, model.one[s]] += value
                transitions += 1
        current = following
    return {'rows': rows, 'dynamic_states_processed': visited,
            'dynamic_transitions': transitions, 'Catalan_states_enumerated': 0}


def complete_section_towers(model, accepted, max_reduced_width=6):
    rows, gates, queries, letters, digest = [], 0, 0, 0, sha256()
    for m in range(1, max_reduced_width+1):
        n, seen, sections = m+16, set(), 0
        for reduced in states(m):
            x = (reduced[0]+16,)+(0,)*16+reduced[1:]
            duration = reduced[0]+466
            sections += 1
            for t in range(duration):
                assert x not in seen
                seen.add(x)
                result = section_membership(x, validate=False)
                assert result['status'] == 'in_suspension'
                assert result['next_section_sweeps'] == (0 if t == 0 else duration-t)
                assert model.read(x) in accepted
                queries += 1
                letters += 2*n
                digest.update(bytes((n,))+bytes(x))
                x = sweep(x)
                gates += n-1
            assert x[0] >= 17 and not any(x[1:17])
        assert len(seen) == suspension_size(n, 16)
        rows.append({'width': n, 'section_states': sections, 'tower_states': len(seen)})
    return {'rows': rows, 'states_checked': queries,
            'physical_section_excursion_sweeps': queries, 'physical_gate_operations': gates,
            'DFA_letters_read': letters, 'state_stream_sha256': digest.hexdigest()}


def sample_catalan(width, rng):
    word = [1]*width+[-1]*width
    rng.shuffle(word)
    height = minimum = cut = 0
    for i, bit in enumerate(word):
        height += bit
        if height < minimum:
            minimum, cut = height, i+1
    result, occupancy = [], 0
    for bit in word[cut:]+word[:cut]:
        if bit == 1:
            occupancy += 1
        else:
            result.append(occupancy)
            occupancy = 0
    return tuple(result)


def normalizer_controls():
    rng = random.Random(816)
    checked = positive = gates = sweeps = 0
    minimal_prefix_controls = []

    def check(x):
        nonlocal checked, positive, gates, sweeps
        result = section_membership(x)
        literal = normalize_to_section(x, 16)
        assert result['status'] == literal['status']
        if result['status'] == 'in_suspension':
            assert result['next_section_sweeps'] == literal['normalization_sweeps']
            positive += 1
        checked += 1
        sweeps += literal['normalization_sweeps']
        gates += literal['normalization_gates']+literal['decode_work']['gate_evaluations']
        return result

    for n in (17, 18, 24, 32, 48, 80):
        for _ in range(100):
            check(sample_catalan(n, rng))
        x = (1,)*16+sample_catalan(n-16, rng)
        for _ in range(20):
            before = check(x)
            suffix = sample_catalan(5, rng)
            after = check(x+suffix)
            assert after['status'] == before['status']
            assert after['next_section_sweeps'] == before['next_section_sweeps']
            for _ in range(31):
                x = sweep(x)
    for n in (18, 32, 64, 100):
        yes = (17,)+(0,)*16+(1,)*(n-17)
        no = (17,)+(0,)*15+(1, 0)+(1,)*(n-18)
        assert yes[:16] == no[:16]
        first, second = check(yes), check(no)
        assert first['next_section_sweeps'] == 0 and second['status'] == 'outside_suspension'
        minimal_prefix_controls.append({'width': n, 'inside': list(yes), 'outside': list(no)})
    return {'queries': checked, 'positive_queries': positive,
            'normalizer_sweeps': sweeps, 'normalizer_and_decode_gates': gates,
            'positive_source_generation_sweeps': 6*20*31,
            'positive_source_generation_gates': sum(20*31*(n-1) for n in (17, 18, 24, 32, 48, 80)),
            'seventeen_cell_necessity_controls': minimal_prefix_controls}


def product_transition_signature(left, right, physical):
    """Sparse full transition histogram for a synchronous binary product."""
    a, b, counts = left.start, right.start, Counter()
    for value in physical:
        for _ in range(value):
            counts[a, b, 1] += 1
            a, b = left.one[a], right.one[b]
        counts[a, b, 0] += 1
        a, b = left.zero[a], right.zero[b]
    return (a, b), tuple(sorted(counts.items()))


def family_controls(prefix_model):
    sector_model, _ = deterministic_sector_model()
    rows, checked, retained, gates, sweeps = [], 0, 0, 0, 0
    for n in range(18, 111, 2):
        survivors = 0
        reference = construct_member(n, [0]*(n//16))['physical']
        signature = product_transition_signature(sector_model, prefix_model, reference)
        for bits in product((0, 1), repeat=n//16):
            x = construct_member(n, bits)['physical']
            fast = section_membership(x)
            literal = normalize_to_section(x, 16)
            assert fast['status'] == literal['status']
            assert (fast['status'] == 'in_suspension') == (bits[0] == 0)
            if not bits[0]:
                assert fast['next_section_sweeps'] == literal['normalization_sweeps'] == 437
                assert product_transition_signature(sector_model, prefix_model, x) == signature
                survivors += 1
            gates += literal['normalization_gates']+literal['decode_work']['gate_evaluations']
            sweeps += literal['normalization_sweeps']
            checked += 1
        expected = filtered_family_count(n, materialize=True)
        assert survivors == expected['exact_count']
        retained += survivors
        rows.append({'width': n, 'members': 1 << (n//16), 'retained': survivors})
    window_rows = []
    for n, a, b in ((64, 0, 0), (64, 1, 1), (64, 17, 17), (78, 17, 9), (34, 20, 20)):
        count = filtered_family_count(n, a, b, materialize=True)
        reference = construct_member(n, [0]*(n//16))['physical']
        members = set()
        for bits in product((0, 1), repeat=count['free_blocks']):
            x = construct_filtered_member(n, bits, a, b)['physical']
            assert x[:a] == reference[:a] and x[n-b:] == reference[n-b:]
            members.add(x)
        assert len(members) == count['exact_count']
        window_rows.append(count)
    return {'rows': rows, 'members_checked': checked, 'retained_members': retained,
            'certified_foreign_members': checked-retained,
            'sector_times_prefix_counter_collisions_checked': retained,
            'product_automaton_full_cartesian_states': sector_model.size*prefix_model.size,
            'normalizer_sweeps': sweeps, 'normalizer_and_decode_gates': gates,
            'window_controls': window_rows,
            'symbolic_controls': [filtered_family_count(10**6),
                                  filtered_family_count(10**6, 1000, 1000),
                                  filtered_family_count(10**50, 10**20, 10**20)]}


def main():
    directory = Path(__file__).resolve().parent
    certificate = prefix_certificate()
    automaton_record = compile_section_automaton()
    model = verify_section_automaton(automaton_record)
    accepted = set(automaton_record['accepted'])
    result = {
        'theorem': 'I_16 membership and next-section clock depend only on the first seventeen cells',
        'prefix_certificate': certificate,
        'prefix_verification': verify_prefix_certificate(certificate),
        'DFA_certificate': automaton_record,
        'Dyck_counts': dyck_language_counts(model, accepted),
        'section_towers': complete_section_towers(model, accepted),
        'normalizer_controls': normalizer_controls(),
        'binary_family': family_controls(model),
        'limits': ['I_16 is not the canonical orbit', 'no section endpoint is computed by the prefix query',
                   'retained binary family is not uniformly classified as foreign'],
    }
    names = ('section_prefix_recognizer.py', 'section_prefix_audit.py', 'sixteen_section.py',
             'snaperz.py', 'canonical_membership.py', 'scalar_counter.py', 'arithmetic_return_family.py',
             'joint_counter_collisions.py', 'balanced_block_filters.py', 'cubic_boolean_invariants.py',
             'balanced_block_filter_audit.py',
             'local_score_obstruction.py', 'sector_counter_obstruction.py', 'template_synthesis.py')
    result['source_sha256'] = {name: sha256((directory/name).read_bytes()).hexdigest() for name in names}
    target = directory/'results/section-prefix-recognizer.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'output': str(target), 'DFA_states': model.size,
                      'tower_states': result['section_towers']['states_checked'],
                      'normalizer_queries': result['normalizer_controls']['queries'],
                      'family_members': result['binary_family']['members_checked'],
                      'family_retained': result['binary_family']['retained_members'],
                      'Dyck_DP_states': result['Dyck_counts']['dynamic_states_processed']}, indent=2))


if __name__ == '__main__':
    main()

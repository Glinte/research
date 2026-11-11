"""Reproduce the joint-promise counter collision certificates and controls."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from balanced_block_filter_audit import deterministic_sector_model
from balanced_block_filters import DeterministicAutomaton
from cubic_boolean_invariants import second_color
from eroding_prefix import ErasureClassifier
from joint_counter_collisions import (
    STEPS, common_features, construct_member, construction_certificate, counter_certificate,
    decode_member, family_count, family_parameters, verify_construction,
    pair_histogram, verify_counter_certificate, verify_member,
)
from pair_marginal_obstruction import canonical_cycle
from sector_counter_obstruction import edge_counts
from snaperz import states, sweep
from template_synthesis import prefix_color


def advance(x, steps):
    for _ in range(steps):
        x = sweep(x)
    return x


def literal_families(counter):
    model = verify_counter_certificate(counter)
    rows, checked, inverse_gates, forward_gates = [], 0, 0, 0
    digest = sha256()
    for blocks in range(1, 7):
        for remainder in range(0, 16, 2):
            width = 16*blocks+remainder
            reference = advance((1,)*width, 14)
            expected = common_features(counter, width)
            assert edge_counts(model, reference) == (expected['final_state'], expected['transition_counts'])
            family = set()
            for bits in product((0, 1), repeat=blocks):
                member = construct_member(width, bits)
                x = member['physical']
                assert x not in family
                family.add(x)
                check = verify_member(x)
                assert check['root_composition_parent'] == member['parent']
                assert advance(member['parent'], STEPS) == x
                assert edge_counts(model, x) == (expected['final_state'], expected['transition_counts'])
                assert pair_histogram(x) == expected['aligned_pair_histogram']
                assert pair_histogram(x, include_pair_parity=True) == expected['pair_parity_histogram']
                assert x[-1] == expected['terminal_coordinate']
                assert x != (width,)+(0,)*(width-1)
                if not any(bits):
                    assert x == reference
                inverse_gates += check['inverse_gate_operations']
                forward_gates += STEPS*(width-1)
                digest.update(bytes((width,))+bytes(x))
            count = family_count(width, materialize=True)
            assert len(family) == count['exact_count']
            checked += len(family)
            rows.append({'width': width, 'members': len(family), 'common_features': expected,
                         'canonical_reference': reference})
    return {'rows': rows, 'distinct_members_checked': checked, 'member_stream_sha256': digest.hexdigest(),
            'independent_inverse_gate_operations': inverse_gates,
            'whole_parent_forward_gate_operations': forward_gates,
            'canonical_phase_sweeps': 14*len(rows), 'complete_canonical_orbits_traversed': 0,
            'erasure_sweeps': 0}


def window_controls():
    rows, checked = [], 0
    for width, prefix, suffix in ((64, 0, 0), (64, 1, 1), (64, 15, 15), (64, 16, 16),
                                  (64, 17, 17), (78, 17, 9), (34, 20, 20), (18, 18, 18)):
        count = family_count(width, prefix, suffix, materialize=True)
        reference = advance((1,)*width, 14)
        family = set()
        for bits in product((0, 1), repeat=count['free_blocks']):
            x = construct_member(width, bits, prefix, suffix)['physical']
            assert x[:prefix] == reference[:prefix] and x[width-suffix:] == reference[width-suffix:]
            assert decode_member(x, prefix, suffix) == bits
            verify_member(x, prefix, suffix)
            family.add(x)
        assert len(family) == count['exact_count']
        checked += len(family)
        rows.append(count)
    return {'rows': rows, 'window_preserving_members_checked': checked}


def finite_foreign_controls():
    rows, sweeps, gates = [], 0, 0
    digest = sha256()
    for width in (16, 18, 20, 24, 32):
        orbit = canonical_cycle(width, cap=100000)
        phases = {x: t for t, x in enumerate(orbit)}
        sweeps += len(orbit)
        gates += len(orbit)*(width-1)
        for x in orbit:
            digest.update(bytes((width,))+bytes(x))
        members = []
        for bits in product((0, 1), repeat=width//16):
            x = construct_member(width, bits)['physical']
            phase = phases.get(x)
            if not any(bits):
                assert phase == (width+13) % len(orbit)
            members.append({'bits': bits, 'canonical_phase': phase})
        rows.append({'width': width, 'canonical_period': len(orbit), 'members': members,
                     'canonical_members': sum(r['canonical_phase'] is not None for r in members),
                     'foreign_members': sum(r['canonical_phase'] is None for r in members)})
    return {'scope': 'complete finite orbit checks only; no all-width foreign claim',
            'rows': rows, 'canonical_orbit_sweeps': sweeps, 'canonical_gate_operations': gates,
            'orbit_stream_sha256': digest.hexdigest()}


def finite_histogram_quotients():
    """Exact finite diagnostic for nonlinear invariant readouts on the promise."""
    model, accepted = deterministic_sector_model()
    classifier = ErasureClassifier(max_states=1000000)
    rows, enumerated = [], 0
    for width in (4, 6, 8, 10, 12):
        root = (width,)+(0,)*(width-1)
        domain = []
        for x in states(width):
            enumerated += 1
            if (model.read(x) in accepted and not prefix_color(x[:3]) and not second_color(x)
                    and classifier.classify(x)[0] == 0):
                domain.append(x)
        ids = {x: i for i, x in enumerate(domain)}
        parents, representatives = list(range(len(domain))), {}

        def find(index):
            while parents[index] != index:
                parents[index] = parents[parents[index]]
                index = parents[index]
            return index

        for i, x in enumerate(domain):
            after = sweep(x)
            assert after in ids
            parents[find(i)] = find(ids[after])
            state, histogram = edge_counts(model, x)
            signature = (state, tuple(histogram), x[-1], x == root,
                         tuple(tuple(row) for row in pair_histogram(x, include_pair_parity=True)))
            if signature in representatives:
                parents[find(i)] = find(representatives[signature])
            else:
                representatives[signature] = i
        components = Counter(find(i) for i in range(len(domain)))
        rows.append({'width': width, 'promised_states': len(domain),
                     'feature_classes': len(representatives), 'invariance_components': len(components),
                     'root_component_states': components[find(ids[root])]})
    return {'scope': 'finite-width diagnostic; no uniform connectivity theorem',
            'features': ['sector-DFA transition histogram', 'final DFA state', 'terminal bit', 'root marker',
                         'aligned pair histogram within each pair-position parity class'],
            'domain': 'erodible states with chi=eta=0 in S0 union S1',
            'rows': rows, 'Catalan_states_enumerated': enumerated,
            'erasure_classifier_work': classifier.statistics()}


def main():
    physical = construction_certificate()
    physical_check = verify_construction(physical)
    model, _ = deterministic_sector_model()
    counter = counter_certificate(model)
    verify_counter_certificate(counter)
    refined = []
    for modulus in (2, 4, 8):
        zero = tuple(model.zero[s]*modulus+(r+1) % modulus
                     for s in range(model.size) for r in range(modulus))
        one = tuple(model.one[s]*modulus+r for s in range(model.size) for r in range(modulus))
        joint = DeterministicAutomaton(zero, one, model.start*modulus)
        certificate = counter_certificate(joint)
        if certificate['status'] == 'certified':
            verify_counter_certificate(certificate)
            refined.append({'cell_position_modulus': modulus, 'base_states': joint.size,
                            'status': 'certified', 'certificate': certificate})
        else:
            refined.append({'cell_position_modulus': modulus, 'base_states': joint.size,
                            'status': 'inconclusive',
                            'reason': 'the supplied blocks have different transition histograms'})
    large = []
    for width, prefix, suffix in ((1000000, 0, 0), (1000000, 1000, 1000), (10**50, 10**20, 10**20)):
        features = common_features(counter, width)
        assert sum(features['transition_counts']) == 2*width
        large.append({'width': str(width), 'family': family_count(width, prefix, suffix),
                      'common_features': features, 'physical_words_expanded': 0})
    result = {'theorem': 'at least 2^floor(n/16) sector-counter survivors inside c=chi=eta=0 and S0 '
                        'at every even width n>=16',
              'physical_certificate': physical, 'physical_verification': physical_check,
              'counter_certificate': counter, 'refined_counter_controls': refined,
              'literal_families': literal_families(counter),
              'window_controls': window_controls(), 'large_symbolic_controls': large,
              'finite_foreign_controls': finite_foreign_controls(),
              'finite_histogram_quotients': finite_histogram_quotients(),
              'limitations': ['all-width result counts survivors, not foreign states',
                              'does not exclude symbolic counting and correction',
                              'richer evolving automata and counter feedback remain outside']}
    directory = Path(__file__).parent
    names = ['joint_counter_collisions.py', 'joint_counter_collision_audit.py', 'sector_counter_obstruction.py',
             'balanced_block_filter_audit.py', 'balanced_block_filters.py', 'snaperz.py',
             'arithmetic_return_family.py', 'eroding_prefix.py', 'template_synthesis.py',
             'cubic_boolean_invariants.py', 'local_score_obstruction.py', 'pair_marginal_obstruction.py']
    result['source_sha256'] = {name: sha256((directory/name).read_bytes()).hexdigest() for name in names}
    target = directory/'results'/'joint-counter-collisions.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'saved': str(target), 'physical_verification': physical_check,
                      'literal_members': result['literal_families']['distinct_members_checked'],
                      'window_members': result['window_controls']['window_preserving_members_checked'],
                      'finite_foreign_controls': result['finite_foreign_controls'],
                      'finite_histogram_quotients': result['finite_histogram_quotients']}, indent=2))


if __name__ == '__main__':
    main()

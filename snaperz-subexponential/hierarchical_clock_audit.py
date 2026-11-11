"""Finite controls for fixed-prefix hierarchies, with reused period evidence."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from hierarchical_clock_models import (binary_tree_endomorphisms, check_prefix_updates,
    encode_phase, increment, prefix_period_profile, shared_branch_bound, single_cycle_bound)
from test_hierarchical_clock_models import small_cycle_codes, supplied_generators


def binary_controls():
    periods = Counter()
    maps = noninjective = transients = lookups = profile_work = 0
    depth, leaves = 3, 8
    leaf_codes = [tuple((value >> shift) & 1 for shift in range(depth-1, -1, -1))
                  for value in range(leaves)]
    for action in binary_tree_endomorphisms(depth):
        maps += 1
        noninjective += len(set(action)) < leaves
        for start in range(leaves):
            current, seen, path = start, {}, []
            while current not in seen:
                seen[current] = len(path)
                path.append(current)
                current = action[current]
                lookups += 1
            entry = seen[current]
            period = len(path)-entry
            periods[period] += 1
            transients += entry > 0
            assert period & (period-1) == 0
            profile = prefix_period_profile([leaf_codes[v] for v in path[entry:]])
            assert profile['periods'][-1] == period
            assert max(profile['ratios']) <= 2
            profile_work += profile['checked_prefix_successors']
    assert maps == 16384 and noninjective == 16256
    assert set(periods) == {1, 2, 4, 8}
    return dict(depth=depth, leaves=leaves, complete_tree_endomorphisms=maps,
                noninjective_maps=noninjective, initial_state_checks=maps*leaves,
                eventual_period_histogram=periods, starts_with_positive_transient=transients,
                constructed_leaf_images=maps*leaves,
                image_bit_evaluations=maps*leaves*depth,
                orbit_table_lookups=lookups, prefix_profile_checks=profile_work)


def sharp_controls():
    costs, candidates = [0, 0], 0
    for period in range(2, 257):
        candidates += period-1
        costs.append(min(d+costs[period//d] for d in range(2, period+1)
                         if period % d == 0))
    work, digit_steps = Counter(), 0
    profiles = 0
    for period in range(1, 257):
        cert = single_cycle_bound(period)
        work.update(cert['factorization_work'])
        assert costs[period] == cert['minimum_sum_nontrivial_ratios']
        radices = cert['attaining_radices']
        orbit = [encode_phase(t, radices) for t in range(period)]
        for phase, word in enumerate(orbit):
            assert increment(word, radices) == orbit[(phase+1) % period]
            digit_steps += 1
        result = prefix_period_profile(orbit)
        profiles += result['checked_prefix_successors']
        assert result['nontrivial_ratio_sum'] == costs[period]
    return dict(supplied_periods=256, independent_factor_dp_candidates=candidates,
                arithmetic_work=work, odometer_increments=digit_steps,
                prefix_successors_checked=profiles, snaperz_periods_discovered=0)


def shared_controls():
    records = []
    for width in range(2, 8):
        domain, generators = supplied_generators(width)
        star = [(0, 0, i) for i in range(len(domain))]
        check = check_prefix_updates(star, generators)
        assert check['compatible']
        assert check['marked_trie_maximum_branching'] == len(domain)
        assert shared_branch_bound(width)['first_informative_split_at_least'] == len(domain)
        records.append(dict(width=width, domain_states=len(domain),
                            generator_table_entries=2*len(domain),
                            construction_gates=(2*width-3)*len(domain),
                            supplied_star_check=check))
    codes, generators = small_cycle_codes()
    alone = check_prefix_updates(codes, generators[:1])
    together = check_prefix_updates(codes, generators)
    assert alone['compatible'] and alone['marked_trie_maximum_branching'] == 5
    assert not together['compatible'] and together['generator'] == 1
    return dict(star_controls=records,
                width_four_scope_control=dict(sweep_only=alone, full_and_tail=together,
                    supplied_encodings=codes, construction_gates=70,
                    orbit_table_lookups=14),
                arithmetic_shared_bounds=[shared_branch_bound(n)
                                         for n in (4, 6, 8, 10, 16, 35, 50, 69, 256)])


def escape_controls():
    code = ('0', '10', '110', '1110', '1111')
    current = code[0]+'00000000'
    initial, states = current, []
    for _ in code:
        states.append(current)
        for i, prefix in enumerate(code):
            if current.startswith(prefix):
                current = code[(i+1) % len(code)]+current[len(prefix):]
                break
        else:
            raise AssertionError('prefix code was not complete')
    assert current == initial and len(set(states)) == 5
    huge = 10**100+7
    assert increment((huge-1,), (huge,)) == (0,)
    return dict(asynchronous_binary_period=5, prefix_code=code,
                finite_ray_prefixes=states, replacement_steps=5,
                supplied_large_radix=huge, radix_bits=huge.bit_length(),
                large_radix_table_materialized=False, large_radix_increment_calls=1,
                large_radix_is_a_computed_snaperz_period=False)


def reused_controls(here):
    records = []
    for name in ('free-word-period-obstruction', 'sweep-tail-group'):
        path = here/'results'/f'{name}.json'
        prior = json.loads(path.read_text())
        for source, digest in prior['source_sha256'].items():
            assert hashlib.sha256((here/source).read_bytes()).hexdigest() == digest, source
        record = dict(previous_audit=f'results/{name}.json',
                      previous_audit_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                      previous_source_hashes_verified=len(prior['source_sha256']),
                      new_snaperz_orbit_sweeps=0)
        if name == 'free-word-period-obstruction':
            record['supplied_canonical_controls'] = [dict(
                width=r['width'], supplied_period=r['literal_period'],
                previously_charged_physical_sweeps=r['literal_sweeps'],
                previously_charged_physical_gates=r['literal_gates'],
                hierarchy_bound=single_cycle_bound(r['literal_period']))
                for r in prior['canonical_controls']]
        else:
            record['previous_primitivity_pair_checks'] = prior['totals']['primitivity_pair_checks']
            record['previous_primitivity_generator_edges'] = prior['totals']['primitivity_generator_edges']
            record['uses_alternating_containment'] = False
        records.append(record)
    return records


def audit():
    here = Path(__file__).resolve().parent
    sources = ('hierarchical_clock_models.py', 'hierarchical_clock_audit.py',
               'test_hierarchical_clock_models.py', 'hierarchical-clock-models.md',
               'sweep-tail-group.md', 'sweep_tail_group.py', 'gate_group.py',
               'free_word_period.py', 'snaperz.py')
    return dict(binary_tree_controls=binary_controls(), sharp_bounds=sharp_controls(),
                shared_models=shared_controls(), escapes=escape_controls(),
                reused_evidence=reused_controls(here),
                source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                               for name in sources},
                limitations=[
                    'Shared full-domain and canonical-only models have different bounds.',
                    'Depth and prefix preservation are essential assumptions.',
                    'The first informative branch may itself have a succinct arithmetic rule.',
                    'No asymptotic lower bound on prime divisors of p_n is proved.',
                    'Supplied periods and orbit codes are not efficient Snaperz constructors.',
                    'No subexponential counter or general counting lower bound follows.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')

"""Build and independently verify two finite all-width partition certificates."""

from collections import Counter
import hashlib
import json
from pathlib import Path
import random
import time

from canonical_membership import normalize_to_section
from leaf_partition_certificate import (BoxSampler, eventual_leaves, leaf_boxes, leaf_id,
                                        pad_input, padding_cut, verify_certificate)
from scalar_counter import _advance
from sixteen_section import is_catalan
from snaperz import catalan_number, sweep


def spanning_certificate(tree, domains, width, rng):
    leaves = {row['leaf'] for row in domains['feasible_leaves']}
    parent = {i: i for i in leaves}
    boxes = leaf_boxes(tree, width)
    samplers = {i: BoxSampler(boxes[i]) for i in sorted(leaves)}
    assert sum(s.size for s in samplers.values()) == catalan_number(width)
    assert all(s.size for s in samplers.values())
    edges, work = [], Counter()

    def find(i):
        while parent[i] != i:
            i = parent[i]
        return i

    for round_index in range(256):
        for source, sampler in samplers.items():
            state = sampler.sample(rng)
            assert leaf_id(tree, state) == source
            work['padding_candidates'] += 1
            cut = padding_cut(state, domains['window'])
            if cut is None:
                work['no_padding_cut'] += 1
                continue
            after = sweep(state)
            work['witness_sweeps'] += 1
            work['witness_gates'] += width-1
            target = leaf_id(tree, after)
            a, b = find(source), find(target)
            if a != b:
                parent[a] = b
                edges.append({'source': source, 'target': target, 'state': state, 'cut': cut})
        if len(edges) == len(leaves)-1:
            break
    else:
        raise RuntimeError('sampling cap reached without a connected witness graph')
    for sampler in samplers.values():
        work.update(sampler.work)
        sampler.ways.cache_clear()
    # A known canonical root-cone phase supplies a self-loop in leaf
    # coordinates, making the stronger autonomous-factor conclusion valid.
    phase = domains['window']
    loop = (width-phase,)+(1,)*phase+(0,)*(width-phase-1)
    loop_cut = padding_cut(loop, domains['window'])
    assert loop_cut is not None and leaf_id(tree, loop) == leaf_id(tree, sweep(loop))
    work['witness_sweeps'] += 1
    work['witness_gates'] += width-1
    return {'width': width, 'rounds': round_index+1, 'edges': edges,
            'self_loop': {'state': loop, 'cut': loop_cut, 'phase_from_root': phase,
                          'leaf': leaf_id(tree, loop)},
            'leaf_sizes': {i: s.size for i, s in samplers.items()}, 'work': dict(work)}


def filtered_collision(tree, source_pair):
    """Same leaf, opposite canonical membership, both in the hard domain."""
    negative = tuple(source_pair['alternative_state'])
    original = list(source_pair['original_state'])
    assert len(negative) == 50
    negative_leaf = leaf_id(tree, negative)
    root = (50,)+(0,)*49
    current, section, positive, terminal = list(root), set(), None, 0
    original_phase = None
    for elapsed in range(2000000):
        if current[0] >= 17 and not any(current[1:17]):
            section.add(tuple(current))
        if positive is None and leaf_id(tree, current) == negative_leaf:
            positive = {'state': tuple(current), 'phase_from_root': elapsed}
        if current == original:
            original_phase = elapsed
        terminal += current[-1]
        _advance(current)
        if current[0] == 50:
            period = elapsed+1
            break
    else:
        raise RuntimeError('root lap cap reached; no completed membership evidence')
    assert positive is not None
    negative_normal = normalize_to_section(negative, 16)
    positive_normal = normalize_to_section(positive['state'], 16)
    assert negative_normal['status'] == positive_normal['status'] == 'in_suspension'
    assert negative_normal['section_state'] not in section
    assert positive_normal['section_state'] in section
    assert original_phase is not None
    prefix_width = source_pair['common_prefix_width']
    prefix = negative[:prefix_width]
    assert tuple(original[:prefix_width]) == prefix and is_catalan(prefix)
    root_widths = source_pair['root_order']+[1]*source_pair['trailing_ones']
    rebuilt = prefix+sum(((k,)+(0,)*(k-1) for k in root_widths), ())
    assert rebuilt == negative
    # A balanced prefix of a canonical (hence erodible) state is erodible;
    # appending roots preserves that property. No long erasure run needed.
    erodibility = {'method': 'balanced canonical prefix followed by roots',
                   'canonical_source_state': original, 'canonical_source_phase': original_phase,
                   'balanced_prefix_width': prefix_width, 'appended_root_widths': root_widths}
    return {'width': 50, 'common_leaf': negative_leaf, 'canonical': positive,
            'noncanonical_state': negative, 'negative_core': 0,
            'negative_erodibility_certificate': erodibility,
            'negative_normalization': negative_normal, 'positive_normalization': positive_normal,
            'complete_root_period': period, 'root_terminal_one_states': terminal,
            'root_section_states': len(section),
            'work': {'root_sweeps': period, 'root_gates': 49*period,
                     'erodibility_prefix_coordinates': prefix_width,
                     'root_append_coordinates': len(negative)-prefix_width}}


def audit():
    started, base = time.monotonic(), Path(__file__).parent
    source = base/'results/membership-tree-learning.json'
    raw = source.read_bytes()
    tree = json.loads(raw)['selected_tree']
    domains = eventual_leaves(tree)
    rng = random.Random(20261108)
    widths = [domains['stable_from_width'], domains['stable_from_width']+1]
    certificate = {'eventual_domains': domains,
                   'base_certificates': [spanning_certificate(tree, domains, n, rng) for n in widths]}
    verified = verify_certificate(tree, certificate)
    print(json.dumps(verified), flush=True)

    # Separate finite controls for the general padding argument. These
    # are not the proof that all larger pair counts work.
    controls, control_gates = [], 0
    for item in certificate['base_certificates']:
        loop = item['self_loop']
        checks = item['edges']+[dict(state=loop['state'], cut=loop['cut'],
                                    source=loop['leaf'], target=loop['leaf'])]
        for edge in checks:
            state = tuple(edge['state'])
            for pairs in (1, 2, 17):
                padded = pad_input(state, edge['cut'], pairs)
                after = sweep(padded)
                assert leaf_id(tree, padded) == edge['source']
                assert leaf_id(tree, after) == edge['target']
                control_gates += len(padded)-1
        controls.append({'base_width': item['width'], 'edge_count': len(checks),
                         'added_pair_counts': [1, 2, 17]})

    collision_source = base/'results/histogram-obstruction.json'
    collision_raw = collision_source.read_bytes()
    pair = json.loads(collision_raw)['actual_long_wait_collision']['selected_collision']
    collision = filtered_collision(tree, pair)
    result = {'source_tree_sha256': hashlib.sha256(raw).hexdigest(),
              'source_collision_sha256': hashlib.sha256(collision_raw).hexdigest(),
              'certificate': certificate, 'verification': verified,
              'padding_controls': controls, 'padding_control_gates': control_gates,
              'filtered_membership_collision': collision,
              'elapsed_seconds': time.monotonic()-started,
              'earlier_erasure_probe': {'status': 'state_limit', 'cap': 100000,
                                        'membership_conclusion': 'none',
                                        'replacement': 'balanced-prefix/root-append proof certificate'},
              'scope': ['Fixed supplied partition; arbitrary width-dependent functions of its leaf ID.',
                        'All-width connectivity is proved on the full Catalan domain, not the erodible suspension.',
                        'The separate width-50 collision rules out relabeling even with those filters.',
                        'Different partitions, additional features, refinements, and recursive predicates remain open.',
                        'No subexponential canonical counter or growth bound for its period is claimed.']}
    names = ['leaf_partition_certificate.py', 'leaf_partition_audit.py', 'countable_membership.py',
             'scalar_counter.py', 'snaperz.py', 'canonical_membership.py', 'eroding_prefix.py']
    result['source_sha256'] = {name: hashlib.sha256((base/name).read_bytes()).hexdigest() for name in names}
    return result


if __name__ == '__main__':
    result = audit()
    destination = Path(__file__).with_name('results')/'leaf-partition-obstruction.json'
    destination.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'output': str(destination), 'verification': result['verification'],
                      'base_work': [{'width': b['width'], 'rounds': b['rounds'], 'work': b['work']}
                                    for b in result['certificate']['base_certificates']],
                      'collision_leaf': result['filtered_membership_collision']['common_leaf'],
                      'collision_phase': result['filtered_membership_collision']['canonical']['phase_from_root'],
                      'seconds': result['elapsed_seconds']}, indent=2))

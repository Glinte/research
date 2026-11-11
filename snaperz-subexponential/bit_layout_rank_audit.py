"""Exact positional-binary cross splices under unrelated input/output layouts."""

from collections import Counter
import hashlib
from itertools import combinations, islice
import json
from pathlib import Path
from random import Random

from bit_layout_rank import (configuration, decode_pair, encoded_witness, order_cut,
                             route_for_cut, tree_cut)
from first_deletion_obstruction import literal_event
from inverse_silence_counting import easy_fibre_clock
from layout_independent_rank import dyadic_parameters, verify
from physical_power_rank import is_catalan


def tree_children(order, comb=False):
    children, count = [], len(order)
    if comb:
        current = order[0]
        for leaf in order[1:]:
            children.append((current, leaf))
            current = count+len(children)-1
    else:
        current = list(order)
        while len(current) > 1:
            following = []
            for i in range(0, len(current)-1, 2):
                children.append((current[i], current[i+1]))
                following.append(count+len(children)-1)
            if len(current) % 2:
                following.append(current[-1])
            current = following
    return children


def layouts(config, seed):
    nvars, bits, width, m = (config[k] for k in ('variable_count', 'cell_bits', 'width', 'corridor'))
    natural = list(range(nvars))
    output_first = list(range(width*bits, nvars))+list(range(width*bits))
    bit_planes = [side*width*bits+cell*bits+bit for bit in reversed(range(bits))
                  for cell in range(width) for side in range(2)]
    marked = config['marked_variables']
    marked_set = set(marked)
    matched = [v for i in range(m) for v in (marked[i], marked[m+i])]
    matched.extend(v for v in natural if v not in marked_set)
    shuffled = natural.copy()
    Random(seed).shuffle(shuffled)
    orders = [('input_then_output', natural), ('output_then_input', output_first),
              ('high_bit_planes_first', bit_planes), ('matched_displacement_m', matched),
              ('shuffled', shuffled)]
    for name, order in orders:
        cut = order_cut(order, config)
        yield name, cut, {'order_variables_validated': nvars, 'order_prefix_variables_read': len(cut)}
    for name, order, comb in (('balanced_natural_tree', natural, False),
                              ('balanced_shuffled_tree', shuffled, False),
                              ('comb_matched_tree', matched, True)):
        children = tree_children(order, comb)
        cut = tree_cut(children, marked, nvars)
        yield name, cut, {'tree_vertices_weighted': 2*nvars-1,
                         'tree_parent_edges_checked': 2*(nvars-1),
                         'tree_subtree_leaves_read': len(cut)}


def check_cut(config, cut, limit=4):
    route = route_for_cut(config, cut)
    e, m = len(route['sites']), config['corridor']
    work, records = Counter(), []
    work['routing_pair_checks'] += m*m
    for ones in islice(combinations(range(e), e//2), limit):
        ones = set(ones)
        signature = tuple(int(i in ones) for i in range(e))
        record = encoded_witness(config, cut, signature)
        physical = record['physical']
        work.update(physical['work'])
        work.update(verify(physical))
        work['routing_pair_checks'] += m*m
        work['encoding_bits_written'] += len(record['word'])
        if config['kind'] == 'event':
            delay, endpoint = literal_event(record['input'], config['power'])
            assert delay == config['power'] and endpoint == record['output']
            work['event_forward_sweeps'] += delay
            work['event_forward_gates'] += delay*(config['width']-1)
            clock, cost = easy_fibre_clock(endpoint)
            assert clock == 2*delay
            work['scalar_prefix_sweeps'] += cost['inverse_sweeps']
            work['scalar_prefix_gates'] += cost['inverse_gates']
        records.append(record)
    marked, h = config['marked_variables'], route['shift']
    allowed = {marked[i] for i in route['sites']} | {marked[i+h] for i in route['sites']}
    for record in records[1:]:
        for i, bit in enumerate(record['word']):
            if i not in allowed:
                work['constant_bit_comparisons'] += 1
                assert bit == records[0]['word'][i]
    lookup = {r['input']: r['output'] for r in records}
    assert len(lookup) == len(records)
    crosses = 0
    for i, row in enumerate(records):
        for j, column in enumerate(records):
            word = tuple(row['word'][v] if v in cut else column['word'][v]
                         for v in range(config['variable_count']))
            x, y = decode_pair(word, config['width'])
            work['cross_bit_coordinates_written'] += len(word)
            work['cross_decode_bit_reads'] += len(word)
            work['cross_domain_cell_checks'] += 2*config['width']
            assert is_catalan(x) and is_catalan(y)
            if row['input_side']:
                assert x == row['input'] and y == column['output']
            else:
                assert x == column['input'] and y == row['output']
            assert (lookup[x] == y) == (i == j)
            crosses += 1
    return {'kind': config['kind'], 'corridor': m, 'power': config['power'],
            'width': config['width'], 'cell_bits': config['cell_bits'],
            'individual_bit_variables': config['variable_count'], 'cut_variables': len(cut),
            'marked_variables_in_cut': route['window_members'], 'marker_mask': route['mask'],
            'selected_shift': h, 'signature_sites': e,
            'proved_identity_size': str(records[0]['identity_size']),
            'signatures_replayed': len(records), 'identity_crosses_checked': crosses,
            'full_signature_enumeration': len(records) == records[0]['identity_size'],
            'all_event_output_fibre_clocks': 2*config['power'] if config['kind'] == 'event' else None,
            'work': dict(work)}


def audit(progress=None):
    path = Path(__file__).with_name('results')/'layout-independent-rank.json'
    raw = path.read_bytes()
    prior = json.loads(raw)
    inherited = {'source': path.name, 'source_sha256': hashlib.sha256(raw).hexdigest(),
                 'balanced_marker_cuts_already_checked': sum(r['balanced_cuts_checked']
                     for r in prior['balanced_cut_combinatorics']['corridors']),
                 'scope': 'the same selector and crossing lemma; finite cut enumeration is reused, not rerun'}
    rows = []
    for m in (9, 18):
        for kind in ('inverse', 'forward', 'event'):
            config = configuration(m, kind=kind)
            for name, cut, construction in layouts(config, 20261107+100*m+len(kind)):
                rows.append({'layout': name, 'layout_construction_work': construction,
                             **check_cut(config, cut)})
            if progress:
                progress(f'bit layouts complete: m={m}, relation={kind}')
    larger = []
    for kind in ('inverse', 'forward', 'event'):
        config = configuration(36, kind=kind)
        for name, cut, construction in layouts(config, 11100+len(kind)):
            if name not in ('matched_displacement_m', 'balanced_shuffled_tree'):
                continue
            larger.append({'layout': name, 'layout_construction_work': construction,
                           **check_cut(config, cut, limit=2)})
    dyadic = []
    for kind in ('inverse', 'forward', 'event'):
        for width in (256, 1024):
            p = dyadic_parameters(width, kind == 'event')
            config = configuration(p['corridor'], p['power'], p['inner_padding'], kind)
            assert config['width'] == width
            order = list(range(config['variable_count']))
            Random(width+len(kind)).shuffle(order)
            cut = order_cut(order, config)
            dyadic.append({'requested_width': width, 'parameters': p,
                           'layout_construction_work': {'order_variables_validated': len(order),
                                                        'order_prefix_variables_read': len(cut)},
                           **check_cut(config, cut)})
    return {'theorem': 'exponential rank for all orders/trees of positional-binary input and output variables',
            'encoding': 'width.bit_length() bits per occupancy; bit zero is least significant',
            'reused_combinatorial_audit': inherited, 'layouts': rows,
            'larger_sampled_layouts': larger, 'dyadic_controls': dyadic,
            'network_consequence': 'every unchanged universal-network contraction tree has a balanced interface whose dimension product is at least the proved identity size',
            'network_evidence_scope': 'cut-factorization proof; no arbitrary-network contraction benchmark is claimed',
            'limitations': ['the domain is full Catalan with chi=eta=0; erodibility unproved',
                            'sampled large identity matrices are not fully enumerated',
                            'other encodings and conditional/implicit transformations remain open',
                            'dense interfaces and explicit universal tables are bounded, not arbitrary coefficient evaluation',
                            'no canonical counting or event scalar-clock hardness theorem follows']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    result = audit(lambda line: print(line, flush=True))
    Path(args.output).write_text(json.dumps(result, indent=2)+'\n')

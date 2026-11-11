"""Audit the exchange embedding and arbitrary-layout section rank witnesses."""

import argparse
import hashlib
from itertools import combinations
import json
from pathlib import Path
from random import Random

from arithmetic_return_family import exchange, work_ledger
from bit_layout_rank import decode_pair, order_cut, route_for_cut, tree_cut
from physical_power_rank import is_catalan
from section_transition_rank import (
    configuration, encoded_witness, exchange_embedding, natural_cut, parameters_for_width, verify,
)
from snaperz import states


def balanced_tree(order):
    level, children, next_id = list(order), [], len(order)
    while len(level) > 1:
        following = []
        for i in range(0, len(level)-1, 2):
            children.append((level[i], level[i+1]))
            following.append(next_id)
            next_id += 1
        if len(level) % 2:
            following.append(level[-1])
        level = following
    return children


def state_digest(state):
    return hashlib.sha256(json.dumps(state, separators=(',', ':')).encode()).hexdigest()


def audit_cut(config, cut, complete_matrix=True):
    route = route_for_cut(config, cut)
    e = len(route['sites'])
    if complete_matrix:
        signatures = [tuple(int(i in ones) for i in range(e))
                      for ones in combinations(range(e), e//2)]
    else:
        signatures = [(1,)*(e//2)+(0,)*(e-e//2), (0,)*(e-e//2)+(1,)*(e//2)]
        signatures = list(dict.fromkeys(signatures))
    records, construction, verification = [], [], []
    for signature in signatures:
        record = encoded_witness(config, cut, signature)
        verification.append(verify(record))
        construction.append(record['constructor_work'])
        records.append(record)
    images = {record['input']: record['output'] for record in records}
    assert len(images) == len(records) == len(set(images.values()))
    crosses = 0
    for i, row in enumerate(records):
        for j, column in enumerate(records):
            mixed = tuple(row['word'][v] if v in cut else column['word'][v]
                          for v in range(config['variable_count']))
            x, y = decode_pair(mixed, config['width'])
            expected_x = row['input'] if row['input_side'] else column['input']
            expected_y = column['output'] if row['input_side'] else row['output']
            assert (x, y) == (expected_x, expected_y)
            assert is_catalan(x) and is_catalan(y)
            assert (images[x] == y) == (i == j)
            crosses += 1
    return {'configuration': config, 'route': route,
            'all_signatures_enumerated': complete_matrix,
            'proved_identity_size': records[0]['identity_size'],
            'literal_signatures_checked': len(records), 'valid_cross_pairs_checked': crosses,
            'cut_bits': len(cut),
            'cut_sha256': state_digest(sorted(cut)),
            'sample_states': [{'signature': record['signature'],
                               'input_sha256': state_digest(record['input']),
                               'output_sha256': state_digest(record['output'])}
                              for record in records[:2]],
            'constructor_work': construction, 'literal_family_work': verification}


def audit():
    embedding_work = work_ledger()
    embedding_checks, formula_gates = 0, 0
    for n in range(1, 9):
        for x in states(n):
            for k in (0, 1, 2, 5, 9):
                record = exchange_embedding(x, k)
                assert exchange(record['input'], embedding_work) == record['output']
                formula_gates += record['formula_gate_evaluations']
                embedding_checks += 1
    natural = []
    for m in range(1, 9):
        config = configuration(m)
        natural.append(audit_cut(config, natural_cut(config)))
    small_cuts = []
    for d, q in ((0, 0), (2, 3)):
        config = configuration(3, d, q)
        marks = set(config['marked_variables'])
        for mask in range(64):
            if not 6 <= 3*mask.bit_count() <= 12:
                continue
            cut = {i for i in range(config['variable_count']) if i % 11 == 0 and i not in marks}
            cut.update(v for j, v in enumerate(config['marked_variables']) if mask >> j & 1)
            small_cuts.append(audit_cut(config, cut))
    actual = []
    config = configuration(4, 31, 435)
    actual.append(audit_cut(config, natural_cut(config)))
    rng = Random(200471)
    for m in (12, 36):
        config = configuration(m, 31, 435)
        order = list(range(config['variable_count']))
        rng.shuffle(order)
        for cut in (order_cut(order, config),
                    tree_cut(balanced_tree(order), config['marked_variables'], len(order))):
            actual.append(audit_cut(config, cut, complete_matrix=False))
    config = configuration(64, 31, 435, padding=7)
    actual.append(audit_cut(config, natural_cut(config), complete_matrix=False))
    widths = [parameters_for_width(n, d, q) for d, q in ((0, 0), (31, 435))
              for n in (10000, 10001, 20000)]
    directory = Path(__file__).resolve().parent
    sources = ('section_transition_rank.py', 'section_transition_rank_audit.py',
               'arithmetic_return_family.py', 'bit_layout_rank.py', 'layout_independent_rank.py',
               'physical_power_rank.py', 'snaperz.py')
    return {'embedding_checks': embedding_checks, 'embedding_literal_work': embedding_work,
            'embedding_formula_gate_evaluations': formula_gates,
            'natural_exchange_cuts': natural, 'small_balanced_marker_cuts': small_cuts,
            'actual_sixteen_section_map': actual, 'all_width_parameter_checks': widths,
            'theorem': 'For fixed d,q and N>=36m+10(d+q)+22, every bit order or binary tree for the full Catalan relation y=P^d A^q E(x) has an identity minor of size at least 2^(m/9)/(m+1) at some cut',
            'clock_promise': 'all witness inputs have the same head and the same supplied step duration',
            'scope': ['full Catalan input and output promise',
                      'fixed-width positional-binary occupancies; all individual bit orders',
                      'explicit universal linear or read-once transition representations',
                      'erodibility and canonical membership are not asserted',
                      'no lower bound for point evaluation, restricted-domain aggregation, or scalar counting'],
            'source_sha256': {name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
                              for name in sources}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(), indent=2)+'\n')

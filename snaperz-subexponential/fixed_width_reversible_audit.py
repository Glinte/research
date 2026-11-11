"""Exact controls for fixed-width reversible-feature certificates."""

from collections import deque
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

from algebraic_membership_audit import record as json_record
from fixed_width_reversible import (
    extend_root_contexts, filter_survivor_bound, lifted_witness, residue_certificate,
    residue_range, verify_residue_certificate,
)
from invertible_score_obstruction import _Partition, reversible_padding, root
from pair_marginal_obstruction import canonical_cycle
from snaperz import catalan_number, states, sweep
from uniform_spectral_obstruction import BinaryGeneralLinear


def grammar_range(group, u, v, modulus):
    """Independent Dyck grammar closure; no conjugate-generator formula."""
    identity = group.identity
    uv = group.product[u][v]
    start = identity, identity, 0
    seen, queue = {start}, deque([start])

    def add(item):
        if item not in seen:
            seen.add(item)
            queue.append(item)

    while queue:
        a, b, r = item = queue.popleft()
        add((group.product[group.product[u][a]][v], group.product[uv][b], (r+1) % modulus))
        for c, d, s in list(seen):
            add((group.product[a][c], group.product[b][d], (r+s) % modulus))
            add((group.product[c][a], group.product[d][b], (s+r) % modulus))
    return seen


def small_group_certificates():
    group = BinaryGeneralLinear(2)
    rows = []
    covered = set()
    for u, v, multiplicity in group.pair_classes():
        certificate = residue_certificate(group, u, v, max_summaries=2000, max_width=24)
        verification = verify_residue_certificate(group, certificate)
        assert residue_range(group, u, v, certificate['modulus']) == grammar_range(
            group, u, v, certificate['modulus'])
        conjugates = {(group.conjugate(h, u), group.conjugate(h, v)) for h in range(6)}
        assert len(conjugates) == multiplicity and not covered.intersection(conjugates)
        covered.update(conjugates)
        certificate.update({'u_matrix': group.matrices[u], 'v_matrix': group.matrices[v],
                            'simultaneous_conjugacy_multiplicity': multiplicity,
                            'verification': verification})
        rows.append(certificate)
    assert len(covered) == 36
    return rows


def replication_controls(certificates):
    """Check disjoint repeated errors and path bounds at the same width."""
    group = BinaryGeneralLinear(2)
    rows = []
    for certificate in certificates:
        if not certificate['forest']:
            continue
        u, v, modulus = certificate['u'], certificate['v'], certificate['modulus']
        verification = verify_residue_certificate(group, certificate)
        padding = reversible_padding(group, u, v)
        for residue in range(modulus):
            edges = [e for e in certificate['forest'] if e['residue'] == residue]
            if not edges:
                continue
            width = verification['exact_collapse_from_width']+2*padding['padding_width']
            width += (residue-width) % modulus
            # The readout changes independently with width and is not invariant.
            readout = [Fraction(((g+1)*(width+3)) % 19-9, 7) for g in range(6)]
            source_set = set()
            literal_loss = Fraction(0)
            edge_loss = sum((readout[e['after']]-readout[e['before']])**2 for e in edges)
            partition = _Partition(6)
            for edge in edges:
                partition.join(edge['before'], edge['after'])
                for bits in product((0, 1), repeat=2):
                    source = lifted_witness(group, certificate, edge, width, bits, padding)
                    assert source not in source_set
                    source_set.add(source)
                    a, b = group.word(u, v, source), group.word(u, v, sweep(source))
                    literal_loss += (readout[b]-readout[a])**2
            assert literal_loss == 4*edge_loss
            root_product = group.word(u, v, root(width))
            component = [g for g in range(6) if partition.find(g) == partition.find(root_product)]
            oscillation = max(readout[g] for g in component)-min(readout[g] for g in component)
            assert oscillation**2 <= 5*literal_loss/4
            rows.append({'u': u, 'v': v, 'width': width, 'residue': residue,
                         'forest_edges': len(edges), 'replication_bits': 2,
                         'distinct_literal_states': len(source_set),
                         'replicated_total_loss': literal_loss, 'forest_error_energy': edge_loss,
                         'root_component_oscillation_squared': oscillation**2,
                         'certified_oscillation_bound': 5*literal_loss/4})
    return rows


def finite_width_controls(certificates):
    """Independent literal checks; their finite scope is explicitly recorded."""
    group = BinaryGeneralLinear(2)
    literal_pairs = 0
    for n in range(1, 9):
        domain = [(x, sweep(x)) for x in states(n)]
        for certificate in certificates:
            u, v = certificate['u'], certificate['v']
            partition = _Partition(6)
            reached = set()
            for x, y in domain:
                a, b = group.word(u, v, x), group.word(u, v, y)
                reached.add(a)
                partition.join(a, b)
                literal_pairs += 1
            assert len({partition.find(g) for g in reached}) == 1
    return {'widths': list(range(1, 9)), 'literal_model_state_pairs': literal_pairs,
            'claim': 'fixed-width readout collapse only at the listed finite widths'}


def larger_control(certificate=None):
    """A nonconstant width-four invariant and its forced large-width failure."""
    group = BinaryGeneralLinear(3)
    u, v = 1, 2
    if certificate is None:
        certificate = residue_certificate(group, u, v, max_summaries=100, max_width=8)
    if certificate['status'] != 'complete':
        certificate = extend_root_contexts(group, certificate, rounds=2)
    if (certificate['u'], certificate['v']) != (u, v):
        raise ValueError('unexpected larger control generators')
    verification = verify_residue_certificate(group, certificate)
    subgroup, queue = {group.identity}, deque([group.identity])
    while queue:
        g = queue.popleft()
        for a in (u, v):
            h = group.product[g][a]
            if h not in subgroup:
                subgroup.add(h)
                queue.append(h)
    assert len(subgroup) == 24
    partition = _Partition(168)
    domain = list(states(4))
    for x in domain:
        partition.join(group.word(u, v, x), group.word(u, v, sweep(x)))
    root_class = partition.find(group.word(u, v, root(4)))
    readout = [int(partition.find(g) == root_class) for g in range(168)]
    scores = [readout[group.word(u, v, x)] for x in domain]
    assert set(scores) == {0, 1}
    edge = next(e for e in certificate['forest'] if readout[e['before']] != readout[e['after']])
    width = verification['exact_collapse_from_width']
    width += (edge['residue']-width) % certificate['modulus']
    witness = lifted_witness(group, certificate, edge, width, ())
    before, after = group.word(u, v, witness), group.word(u, v, sweep(witness))
    assert readout[before] != readout[after]
    return {'certificate': certificate, 'verification': verification,
            'generated_subgroup_order': len(subgroup),
            'small_width_control': {'width': 4, 'literal_states': len(domain),
                                    'readout': readout, 'positive_states': sum(scores),
                                    'exactly_invariant': True, 'nonconstant': True},
            'large_width_failure': {'width': width, 'source': witness,
                                    'before_readout': readout[before], 'after_readout': readout[after]}}


def filter_controls(certificates):
    """Check I<=2F independently of the representation and count foreign prefixes."""
    canonical = set(canonical_cycle(4))
    domain = list(states(4))
    foreign = [x for x in domain if x not in canonical]
    cases = tight_nonzero = 0
    for bits in product((0, 1), repeat=len(foreign)):
        accepted = canonical | {x for x, bit in zip(foreign, bits) if bit}
        errors = sum((x in accepted) != (sweep(x) in accepted) for x in domain)
        false_positives = sum(bits)
        assert errors <= 2*false_positives
        tight_nonzero += int(errors == 2*false_positives and errors > 0)
        cases += 1
    prefixes = ((1, 2, 1, 0), (3, 0, 1, 0), (2, 2, 0, 0))
    prefix_rows = []
    for n in range(4, 11):
        family = {prefix+tail for prefix in prefixes for tail in states(n-4)}
        assert len(family) == 3*catalan_number(n-4)
        assert all(sweep(x) in family and x[0] < n for x in family)
        prefix_rows.append({'width': n, 'distinct_foreign_states': len(family)})
    group = BinaryGeneralLinear(2)
    certificate = next(c for c in certificates if (c['u'], c['v']) == (0, 1))
    verification = verify_residue_certificate(group, certificate)
    width = verification['exact_collapse_from_width']+20*verification['replication_block_width']
    bound = filter_survivor_bound(group, certificate, width)
    return {'all_sound_boolean_filters_checked_at_width_four': cases,
            'nonzero_tight_crossing_bounds': tight_nonzero,
            'paid_canonical_sweeps_for_small_control': len(canonical),
            'foreign_prefix_controls': prefix_rows, 'symbolic_large_width_bound': bound}


def audit(large_certificate=None):
    certificates = small_group_certificates()
    replication = replication_controls(certificates)
    larger = larger_control(large_certificate)
    robust_thresholds = []
    for c in certificates:
        verification = c['verification']
        t = (32*(c['group_order']-1)-1).bit_length()
        robust_thresholds.append(verification['exact_collapse_from_width']+
                                 t*verification['replication_block_width'])
    return {'theorem': 'fixed-width oscillation is at most (m-1)*I/2^t, with arbitrary width-dependent readouts',
            'small_group': {'group_order': 6, 'ordered_pairs_covered': 36,
                            'model_pair_classes': len(certificates), 'certificates': certificates,
                            'maximum_exact_collapse_threshold': max(c['verification']['exact_collapse_from_width']
                                                                    for c in certificates),
                            'maximum_robust_certificate_exclusion_threshold': max(robust_thresholds)},
            'literal_fixed_width_replication': replication,
            'total_replicated_states_checked': sum(r['distinct_literal_states'] for r in replication),
            'finite_width_controls': finite_width_controls(certificates),
            'sound_filter_controls': filter_controls(certificates),
            'larger_nonconstant_control': larger,
            'limitations': ['full Catalan-domain invariance or total squared loss is required',
                            'no general counting lower bound or assumed period growth',
                            'singular, position-dependent and larger growing models remain outside']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    parser.add_argument('--large-certificate')
    args = parser.parse_args()
    cached = json.loads(Path(args.large_certificate).read_text()) if args.large_certificate else None
    Path(args.output).write_text(json.dumps(json_record(audit(cached)), indent=2)+'\n')

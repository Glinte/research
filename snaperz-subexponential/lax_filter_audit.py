"""Finite weak-filter pilot; orbit construction and adversarial work are charged."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import random

from arithmetic_return_family import Family, decode_canonical, tail_power, work_ledger
from canonical_membership import normalize_to_section
from eroding_prefix import ErasureClassifier, ErasureLimit
from lax_filter_cascade import (
    cascade_trace, coverage, enumerate_pair_hull, expected_survivors,
    passes, projection_filters,
)
from scalar_counter import _advance
from snaperz import states


def section_orbit(n):
    x, period, terminal, section = [n]+[0]*(n-1), 0, 0, []
    work = work_ledger()
    witness = (1,)*32+(3, 0, 0)+(1,)*15 if n == 50 else None
    phases = [None]*(n-2) if witness else None
    triple_tests = 0
    while True:
        if x[0] >= 17 and not any(x[1:17]):
            section.append(tail_power((x[0]-16,)+tuple(x[17:]), 15, work))
        if witness:
            for i in range(n-2):
                if phases[i] is None:
                    triple_tests += 1
                    if tuple(x[i:i+3]) == witness[i:i+3]:
                        phases[i] = period
        terminal += x[-1]
        _advance(x)
        period += 1
        if x[0] == n:
            break
        if period >= 1000000:
            raise RuntimeError('reference root lap exceeded its explicit cap')
    assert len(set(section)) == len(section)
    assert sum(y[0]+466 for y in section) == period
    record = {'width': n, 'residual_width': n-16, 'period': period,
              'terminal_visits': terminal, 'section_size': len(section),
              'construction': {'root_sweeps': period, 'root_gate_evaluations': period*(n-1),
                               'section_tests': period, 'normalization': work,
                               'triple_witness_tuple_tests': triple_tests}}
    if witness:
        assert all(t is not None for t in phases)
        normalized = normalize_to_section(witness)
        assert normalized['status'] == 'in_suspension'
        assert normalized['reduced_state'] not in set(section)
        record['triple_blind_spot'] = {
            'state': witness, 'matching_canonical_phases': phases,
            'noncanonical_section_normalization': normalized,
            'erodibility_certificate': 'concatenation of canonical roots',
            'scope': 'every sound filter of one consecutive triple accepts this state'}
    return section, record


def root_composition(m, mask):
    cuts = [0]+[i for i in range(1, m) if mask & (1 << (i-1))]+[m]
    return tuple(v for a, b in zip(cuts, cuts[1:]) for v in (b-a,)+(0,)*(b-a-1))


def erodible_negatives(m, positive_set, seed):
    if m <= 12:
        masks, mode = list(range(1 << (m-1))), 'all root compositions'
    else:
        rng, chosen = random.Random(seed), set()
        while len(chosen) < 2048:
            chosen.add(rng.getrandbits(m-1))
        masks, mode = sorted(chosen), '2048 distinct seeded root compositions'
    work = work_ledger()
    candidates = {tail_power(root_composition(m, mask), 15, work) for mask in masks}
    assert len(candidates) == len(masks)
    return sorted(candidates-positive_set), {
        'distribution': mode, 'seed': seed, 'candidates': len(masks),
        'excluded_canonical': len(candidates & positive_set), 'normalization_work': work,
        'soundness': 'decoded physical section is a concatenation of roots; hence erodible',
        'limitation': 'not a uniform sample of all noncanonical states'}


def diagnostic(negatives, filters, seed):
    result = coverage(negatives, filters)
    masks = result.pop('rejection_masks')
    rng, order = random.Random(seed), list(range(len(filters)))
    rng.shuffle(order)
    result['blind_spots'] = result['histogram'].get(0, 0)
    result['minimum_rejecting_filters'] = min(result['histogram'])
    result['cascade_seed'] = seed
    result['cascade'] = cascade_trace(masks, len(negatives), order)
    result['expected_survivors_with_replacement'] = {
        str(k): str(expected_survivors(result['histogram'], len(filters), k))
        for k in (1, 2, 4, 8, 16, 32)}
    return result


def adversarial_check(section, filters, cap=200000):
    hull = enumerate_pair_hull(section, node_cap=cap, witness_cap=40)
    false = hull.pop('witnesses')
    # Complete smaller hulls: test every false positive. Capped hulls: first 32 only.
    challenges = false if hull['status'] == 'complete' else false[:32]
    work, rejections = work_ledger(), Counter()
    first_exit = []
    for original in challenges:
        x = original
        assert passes(x, filters)
        for t in range(1, 9):
            x, _ = Family(31, 435).step(x, work)
            if not passes(x, filters):
                rejections[t] += 1
                first_exit.append(t)
                break
        else:
            rejections['not_rejected_by_8'] += 1
            first_exit.append(None)
    # Find one independently certified erodible challenge. Unknowns stay unknown.
    classifier, decode_work, erodible, unknown = ErasureClassifier(max_states=500000), work_ledger(), None, 0
    for original in challenges:
        physical = decode_canonical(original, 16, decode_work)
        try:
            core, depth = classifier.classify(physical)
        except ErasureLimit:
            unknown += 1
            continue
        if core == 0:
            erodible = {'reduced_state': original, 'physical_section': physical,
                        'erasure_time': depth}
            break
    return {**hull, 'node_cap': cap, 'challenges': challenges, 'first_rejection_times': first_exit,
            'rejection_histogram': dict(rejections), 'return_map_work': work,
            'erodible_false_positive': erodible, 'erasure_unknown_queries': unknown,
            'erasure_work': classifier.statistics(), 'decode_work': decode_work,
            'scope': 'short-time rejection is checked only for the listed challenges'}


def audit():
    rows = []
    for n in (20, 24, 25, 26, 28, 32, 34, 40, 50):
        section, row = section_orbit(n)
        positive_set, m = set(section), n-16
        negative, construction = erodible_negatives(m, positive_set, 419+n)
        pools = {'erodible_section': negative}
        if m <= 12:
            pools['full_domain'] = [x for x in states(m) if x not in positive_set]
            construction['full_domain_states_enumerated'] = len(pools['full_domain'])+len(section)
        row['negative_construction'] = construction
        row['filters'] = []
        for arity in (1, 2):
            filters = projection_filters(section, arity)
            row['filters'].append({
                'arity': arity, 'filter_count': len(filters),
                'allowed_entries': sum(len(allowed) for _, allowed in filters),
                'construction_tuple_evaluations': len(filters)*len(section),
                'populations': {name: diagnostic(xs, filters, 871+n+arity)
                                for name, xs in pools.items()}})
            if arity == 2 and n in (32, 34, 40, 50):
                row['adversarial_pair_hull'] = adversarial_check(section, filters)
        rows.append(row)
        print(n, 'period', row['period'], 'section', len(section), flush=True)
    directory = Path(__file__).resolve().parent
    sources = ('lax_filter_audit.py', 'lax_filter_cascade.py', 'arithmetic_return_family.py',
               'canonical_membership.py', 'eroding_prefix.py', 'snaperz.py', 'scalar_counter.py')
    return {'rows': rows,
            'scope': ['allowed sets use a supplied complete canonical section orbit',
                      'full root laps are charged; this is not a faster membership constructor',
                      'finite populations and targeted challenges do not give uniform rejection rates',
                      'capped pair-hull counts are lower bounds only'],
            'source_sha256': {name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
                              for name in sources}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(), indent=2)+'\n')

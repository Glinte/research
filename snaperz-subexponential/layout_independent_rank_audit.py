"""Charged finite cut and physical audits for the all-layout rank theorem."""

from collections import Counter
from itertools import combinations, islice
import json
from pathlib import Path
from random import Random

from first_deletion_obstruction import literal_event
from inverse_silence_counting import easy_fibre_clock
from layout_independent_rank import (dyadic_parameters, event_witness,
                                     select_shift, verify, witness)
from physical_power_rank import is_catalan


def signatures(e, limit=None):
    choices = combinations(range(e), e//2)
    if limit is not None:
        choices = islice(choices, limit)
    for ones in choices:
        ones = set(ones)
        yield tuple(int(i in ones) for i in range(e))


def combinatorial_audit(max_corridor=8):
    rows, work = [], Counter()
    for m in range(1, max_corridor+1):
        counts, worst = Counter(), None
        for mask in range(1 << (2*m)):
            work['candidate_masks'] += 1
            if not 2*m <= 3*mask.bit_count() <= 4*m:
                continue
            route = select_shift(m, mask)
            e = len(route['sites'])
            counts[e] += 1
            work['valid_cut_pair_checks'] += m*m
            work['valid_cut_group_comparisons'] += 2*(2*m-1)
            if worst is None or e < worst['sites']:
                worst = {'mask': mask, 'sites': e, 'shift': route['shift'],
                         'source_side': route['source_side']}
            assert 9*e > m
        rows.append({'corridor': m, 'window_cells': 2*m, 'balanced_cuts_checked': sum(counts.values()),
                     'best_routing_size_histogram': dict(sorted(counts.items())),
                     'worst_cut': worst, 'proved_sites_at_least': m//9+1})
    return {'corridors': rows, 'work': dict(work),
            'scope': 'all balanced subsets only at these finite window sizes; the all-width bound is proved separately'}


def cross_audit(pairs, cut, source_side, work):
    n = len(pairs[0][0])
    expected = dict(pairs)
    assert len(expected) == len(pairs)
    crosses = 0
    for i, (rx, ry) in enumerate(pairs):
        for j, (cx, cy) in enumerate(pairs):
            x = tuple(rx[v] if v in cut else cx[v] for v in range(n))
            y = tuple(ry[v] if v in cut else cy[v] for v in range(n))
            assert x == (rx if source_side else cx)
            assert y == (cy if source_side else ry)
            assert is_catalan(x) and is_catalan(y)
            assert (expected[x] == y) == (i == j)
            crosses += 1
            work['cross_spliced_coordinates'] += 2*n
            work['cross_domain_cell_checks'] += 2*n
    return crosses


def physical_cut_audit(m, mask, power=None, padding=0, limit=8, event=True):
    route = select_shift(m, mask)
    work, rows = Counter(), []
    e = len(route['sites'])
    work['routing_pair_checks'] += m*m
    for bits in signatures(e, limit):
        record = witness(m, mask, bits, power, padding)
        work.update(record['work'])
        work.update(verify(record))
        work['routing_pair_checks'] += m*m
        work['source_coordinates_written'] += record['width']
        rows.append(record)
    n, a, k = rows[0]['width'], rows[0]['window_start'], rows[0]['power']
    # Outside W include unrelated scattered cells on both sides. They are
    # constant across all signatures and must not invalidate a cross promise.
    cut = {i for i in range(n) if i % 3 == 0 and not a <= i < a+2*m}
    cut.update(a+i for i in range(2*m) if mask >> i & 1)
    crosses = cross_audit([(r['source'], r['target']) for r in rows], cut,
                          route['source_side'], work)
    result = {'corridor': m, 'mask': mask, 'power': k, 'width': n,
              'window_start': a, 'shift': route['shift'], 'source_side': route['source_side'],
              'signature_sites': e, 'proved_identity_size': str(rows[0]['identity_size']),
              'signatures_replayed': len(rows), 'full_signature_enumeration': len(rows) == rows[0]['identity_size'],
              'identity_cross_pairs_checked': crosses}
    if event:
        events = [event_witness(r) for r in rows]
        for ev in events:
            delay, endpoint = literal_event(ev['input'], ev['delay'])
            assert delay == k and endpoint == ev['output']
            work['event_forward_sweeps'] += k
            work['event_forward_gates'] += k*(ev['width']-1)
            clock, cost = easy_fibre_clock(endpoint)
            assert clock == 2*k
            work['scalar_prefix_sweeps'] += cost['inverse_sweeps']
            work['scalar_prefix_gates'] += cost['inverse_gates']
            if k >= 15:
                assert ev['input'][1:17] == (0,)*16
        event_cut = {i+k+2 for i in cut}
        event_cut.update(range(0, k+2, 2))
        event_crosses = cross_audit([(r['input'], r['output']) for r in events], event_cut,
                                   1-route['source_side'], work)
        result['first_event'] = {'width': events[0]['width'], 'delay': k,
                                 'cross_pairs_checked': event_crosses,
                                 'all_output_fibre_clocks': 2*k,
                                 'exact_sixteen_zero_section': k >= 15}
    result['work'] = dict(work)
    return result


def audit(progress=None):
    combinatorial = combinatorial_audit()
    small = []
    for m in range(1, 5):
        work, cut_count, signatures_count, crosses = Counter(), 0, 0, 0
        for mask in range(1 << (2*m)):
            if not 2*m <= 3*mask.bit_count() <= 4*m:
                continue
            row = physical_cut_audit(m, mask, limit=None)
            cut_count += 1
            signatures_count += row['signatures_replayed']
            crosses += row['identity_cross_pairs_checked']
            work.update(row['work'])
        small.append({'corridor': m, 'all_balanced_cuts': cut_count,
                      'all_signatures_replayed': signatures_count,
                      'cross_pairs_per_relation': crosses, 'work': dict(work)})
        if progress:
            progress(f'all physical cuts complete: m={m}, cuts={cut_count}')
    larger, rng = [], Random(20261107)
    for m in (9, 18, 36):
        masks = [('contiguous', (1 << m)-1),
                 ('alternating', sum(1 << i for i in range(0, 2*m, 2)))]
        for count in ((2*m+2)//3, m, (4*m)//3):
            masks.append((f'scattered_{count}', sum(1 << i for i in rng.sample(range(2*m), count))))
        for label, mask in masks:
            larger.append({'cut_family': label, **physical_cut_audit(m, mask, padding=5)})
        if progress:
            progress(f'larger cut witnesses complete: m={m}')
    dyadic = []
    for event in (False, True):
        for width in (128, 256, 512, 1024):
            p = dyadic_parameters(width, event)
            m = p['corridor']
            record = physical_cut_audit(m, (1 << m)-1, p['power'], p['inner_padding'], limit=4, event=event)
            assert (record['first_event']['width'] if event else record['width']) == width
            dyadic.append({'requested_width': width, 'event_relation': event,
                           'parameters': p, 'audit': record})
    return {'theorem': 'exponential exact rank in every ordering and binary tree of aligned whole-cell input/output pairs',
            'promise': 'all cross inputs and outputs Catalan with chi=eta=0; erodibility unproved',
            'balanced_cut_combinatorics': combinatorial, 'all_small_physical_cuts': small,
            'larger_sampled_cuts': larger, 'dyadic_controls': dyadic,
            'huge_parameter_arithmetic_only': {'width': 10**30, 'power': dyadic_parameters(10**30),
                                              'event': dyadic_parameters(10**30, True)},
            'limitations': ['finite audits do not enumerate arbitrary layouts at unbounded width; the theorem does',
                            'large identity sizes are proved analytically, with explicitly limited samples replayed',
                            'different variable groupings, nonlinear encodings, and erodible-only restrictions remain open',
                            'event scalar clocks are all 2k; no scalar hardness conclusion follows',
                            'literal event evaluation is polynomial on the witness family; no general runtime lower bound']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    result = audit(lambda line: print(line, flush=True))
    Path(args.output).write_text(json.dumps(result, indent=2)+'\n')

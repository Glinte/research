"""Finite permutation checks and polynomially constructed large witnesses.

The small-domain screen explicitly lists Catalan states. Large queries use
supplied ranks only. Neither part computes a new canonical period.
"""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from interval_order import isometry_pieces, unrank as lex_unrank
from reflection_order import (ReflectionOrder, embedded_witness, piece_bound,
                              recursive_piece_bound, recursive_witness)
from snaperz import catalan_number, states, sweep


def literal_reflection(x, phase, work):
    y = retiming_word(x, work)
    action = sweep if phase >= 0 else inverse_sweep
    for _ in range(abs(phase)):
        y = action(y)
    work['literal_phase_gates'] += abs(phase) * max(0, len(x) - 1)
    return y


def full_domains():
    rows, checks, construction, independent = [], Counter(), Counter(), Counter()
    digest = sha256()
    for recursive in (False, True):
        order = ReflectionOrder(10, construction, recursive_fallback=recursive)
        for n in range(11):
            domain = tuple(states(n))
            for phase in (-2, -1, 0, 1, 3):
                ranks = {x: order.rank(x, phase) for x in domain}
                assert set(ranks.values()) == set(range(len(domain)))
                for x, rank in ranks.items():
                    assert order.unrank(n, rank, phase) == x
                    image = literal_reflection(x, phase, independent)
                    assert ranks[image] == order.reflected_rank(n, rank, phase)
                    checks['state_phase_order_cases'] += 1
                if phase == 0:
                    ordered = sorted(domain, key=ranks.__getitem__)
                    companion = [ranks[literal_reflection(x, -1, independent)] for x in ordered]
                    ordinary = [ranks[sweep(x)] for x in ordered]
                    independent['literal_sweep_gates'] += len(domain) * max(0, n - 1)
                    cp, ap = isometry_pieces(companion), isometry_pieces(ordinary)
                    if not recursive and n >= 7:
                        bound = piece_bound(n)
                        assert cp >= bound['companion_piece_lower_bound']
                        assert ap >= bound['sweep_piece_lower_bound']
                    digest.update(repr((recursive, n, companion, ordinary)).encode())
                    rows.append(dict(fallback='recursive' if recursive else 'lex',
                                     width=n, states=len(domain), companion_pieces=cp,
                                     sweep_pieces=ap, normalized_reflection_pieces=
                                     isometry_pieces([order.reflected_rank(n, r)
                                                      for r in range(len(domain))])))
    return dict(rows=rows, checks=dict(checks), constructor_work=dict(construction),
                independent_work=dict(independent), permutation_sha256=digest.hexdigest())


def finite_seeds():
    order = ReflectionOrder(4, recursive_fallback=True)
    cycles = []
    for j, length in ((0, 3), (1, 6)):
        start = order.fixed.unrank(4, -1, j)
        x, cycle = start, []
        for _ in range(length):
            cycle.append(x)
            x = sweep(x)
        assert x == start and len(set(cycle)) == length
        assert inverse_sweep(retiming_word(start)) == start
        cycles.append(dict(states=cycle, ranks=[order.rank(x) for x in cycle]))
    phases = []
    for t in range(6):
        pair = [cycles[j]['ranks'][t % len(cycles[j]['ranks'])] for j in (0, 1)]
        assert abs(pair[1] - pair[0]) > 1
        phases.append(dict(odd_phase_mod_12=2*t+1, inverse_seed_ranks=pair))
    lex_seeds = []
    small = tuple(states(3))
    indices = {x: i for i, x in enumerate(small)}
    for k in range(5):
        images = [indices[order.power(retiming_word(x), k)] for x in small]
        edge = (0, 0, 0, 1, 1)[k]
        assert abs(images[edge + 1] - images[edge]) > 1
        lex_seeds.append(dict(phase=k, permutation=images, bad_edge=edge))
    return dict(recursive_cycles=cycles, recursive_phase_rows=phases,
                lex_phase_rows=lex_seeds)


def check_witness(witness, order, independent):
    x, y = witness['source_pair']
    hx, hy = witness['image_pair']
    assert (literal_reflection(x, -1, independent),
            literal_reflection(y, -1, independent)) == (hx, hy)
    a, b = witness['input_ranks']
    c, d = witness['output_ranks']
    assert b == a + 1 and abs(d - c) > 1
    assert order.unrank(len(x), a) == x and order.unrank(len(y), b) == y
    assert (order.rank(hx), order.rank(hy)) == (c, d)
    if order.recursive_fallback:
        assert retiming_word(x, independent) == x and retiming_word(y, independent) == y


def witnesses():
    construction, independent, checks, rows = Counter(), Counter(), Counter(), []
    lex = ReflectionOrder(200, construction)
    rec = ReflectionOrder(201, construction, recursive_fallback=True)
    digest = sha256()
    for n in range(7, 14):
        starts = set()
        for prefix in states(n - 7):
            witness = embedded_witness(prefix, lex)
            check_witness(witness, lex, independent)
            starts.add(witness['input_ranks'][0])
            digest.update(repr(witness).encode())
            checks['small_lex_witnesses'] += 1
        assert len(starts) == piece_bound(n)['forced_bad_edges']
    for n in range(11, 20, 2):
        size = recursive_piece_bound(n, rec.fixed)['forced_bad_edges']
        starts = set()
        for rank in range(size):
            witness = recursive_witness(n, rank, rec)
            check_witness(witness, rec, independent)
            starts.add(witness['input_ranks'][0])
            digest.update(repr(witness).encode())
            checks['small_recursive_witnesses'] += 1
        assert len(starts) == size
    for n in (40, 100, 200):
        size = catalan_number(n - 7)
        for rank in (0, size // 2, size - 1):
            witness = embedded_witness(lex_unrank(n - 7, rank), lex)
            check_witness(witness, lex, independent)
            rows.append(dict(fallback='lex', supplied_prefix_rank=rank,
                             bound=piece_bound(n), witness=witness))
    for n in (41, 101, 201):
        bound = recursive_piece_bound(n, rec.fixed)
        size = bound['forced_bad_edges']
        for rank in (0, size // 2, size - 1):
            witness = recursive_witness(n, rank, rec)
            check_witness(witness, rec, independent)
            rows.append(dict(fallback='recursive', bound=bound, witness=witness))
    return dict(checks=dict(checks), large_rows=rows, constructor_work=dict(construction),
                independent_work=dict(independent), small_witness_sha256=digest.hexdigest())


def large_supplied_ranks():
    construction, independent, rows = Counter(), Counter(), []
    for recursive in (False, True):
        order = ReflectionOrder(200, construction, recursive_fallback=recursive)
        for n in (40, 64, 100, 200):
            size = catalan_number(n)
            for phase in (0, 1):
                for rank in (0, size // 4, size // 2, size - 1):
                    x = order.unrank(n, rank, phase)
                    assert order.rank(x, phase) == rank
                    image = literal_reflection(x, phase, independent)
                    assert order.rank(image, phase) == order.reflected_rank(n, rank, phase)
                    rows.append(dict(fallback='recursive' if recursive else 'lex',
                                     width=n, phase=phase, supplied_rank=rank,
                                     state_sha256=sha256(repr(x).encode()).hexdigest()))
    return dict(rows=rows, constructor_work=dict(construction), independent_work=dict(independent))


def main():
    here = Path(__file__).resolve().parent
    result = dict(full_domains=full_domains(), finite_seeds=finite_seeds(),
                  witnesses=witnesses(), supplied_ranks=large_supplied_ranks(),
                  canonical_period_computed=False,
                  scope='Explicit full-domain interval representations in two specified orders only.',
                  work_scope='Selected arithmetic and local-gate counts; not a complete bit-operation ledger.')
    sources = ('reflection_order.py', 'test_reflection_order.py', 'reflection_order_audit.py',
               'reflection_fixed_points.py', 'interval_order.py', 'crossing_duality.py',
               'arithmetic_return_family.py', 'snaperz.py')
    result['source_sha256'] = {name: sha256((here / name).read_bytes()).hexdigest() for name in sources}
    target = here / 'results' / 'reflection-order.json'
    target.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(output=str(target), checks=result['full_domains']['checks'],
                          witnesses=result['witnesses']['checks'],
                          large_witnesses=len(result['witnesses']['large_rows']),
                          supplied_ranks=len(result['supplied_ranks']['rows']))))


if __name__ == '__main__':
    main()

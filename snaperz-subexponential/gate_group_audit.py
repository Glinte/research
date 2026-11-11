"""Reproducible finite checks for the local-gate group dimension theorem.

Small permutation domains are deliberately enumerated and charged.
The large-width bounds use Catalan arithmetic, not root-orbit data.
Jordan's classical theorem is a cited mathematical input, not tested here.
"""

import hashlib
from itertools import product
import json
from pathlib import Path

from gate_group import (dimension_bound, gate_power, isolating_exponent,
                        least_block, permute_cycle, relation_difference,
                        root_cycle, word_to_ones)
from snaperz import states


def literal_gate(state, i):
    result = list(state)
    a, b = result[i:i + 2]
    if a == 1:
        result[i:i + 2] = b + 1, 0
    elif a >= 2:
        result[i:i + 2] = a - 1, b + 1
    return tuple(result)


def transitivity_controls():
    rows = []
    for width in range(1, 10):
        count = powered = literal = 0
        for state in states(width):
            count += 1
            word = word_to_ones(state)
            powered += len(word)
            after = state
            for index, exponent in word:
                for _ in range(exponent):
                    assert after[index] >= 2
                    after = literal_gate(after, index)
                    literal += 1
            assert after == (1,) * width
            assert sum(k for _, k in word) == width * (width - 1) // 2 - sum(
                i * a for i, a in enumerate(state))
        rows.append(dict(width=width, enumerated_states=count,
                         constructor_powered_gate_calls=powered,
                         independent_literal_gates=literal))
    return rows


def prime_controls():
    rows = []
    for width in (2, 3, 5, 7, 11):
        domain = tuple(states(width))
        assert len(domain) <= 60000
        index = {x: i for i, x in enumerate(domain)}
        first = tuple(index[literal_gate(x, 0)] for x in domain)
        assert sorted(first) == list(range(len(domain)))
        exponent = isolating_exponent(width)
        unseen = set(range(len(domain)))
        cycle_lengths, isolated, comparisons = {}, [], 0
        while unseen:
            start = min(unseen)
            cycle, current = [], start
            while current in unseen:
                unseen.remove(current)
                cycle.append(current)
                current = first[current]
            assert current == start
            cycle_lengths[len(cycle)] = cycle_lengths.get(len(cycle), 0) + 1
            for phase, label in enumerate(cycle):
                expected = domain[cycle[(phase + exponent) % len(cycle)]]
                actual = gate_power(domain[label], 0, exponent)
                assert actual == expected
                comparisons += 1
                if actual != domain[label]:
                    isolated.append(domain[label])
        assert set(isolated) == set(root_cycle(width))
        row = dict(width=width, enumerated_states=len(domain),
                   exponent=exponent, exponent_bits=exponent.bit_length(),
                   first_gate_cycle_histogram=cycle_lengths,
                   isolated_support=len(isolated), isolated_cycle_length=width,
                   independent_literal_gates=len(domain),
                   constructor_powered_gate_calls=comparisons,
                   cycle_table_entries_visited=len(domain),
                   jordan_hypotheses_apply=width >= 5)
        if width in (3, 5, 7):
            generators = (first,) + tuple(
                tuple(index[literal_gate(x, i)] for x in domain)
                for i in range(1, width - 1))
            row['independent_literal_gates'] += (width - 2) * len(domain)
            root = index[(width,) + (0,) * (width - 1)]
            checks, work = 0, {}
            for other in range(len(domain)):
                if other == root:
                    continue
                block, paid = least_block(generators, root, other)
                assert len(block) == len(domain)
                for key, value in paid.items():
                    work[key] = work.get(key, 0) + value
                checks += 1
            row['primitivity_checks'] = checks
            row['primitivity_work'] = work
            row['permutation_validation_entries'] = checks * len(domain) * (width - 1)
        rows.append(row)
    return rows


def field_controls():
    rows = []
    for characteristic in (0, 2, 3, 5):
        candidates = checks = 0
        reduce = (lambda x: x % characteristic) if characteristic else (lambda x: x)
        for raw in product((-1, 0, 1), repeat=5):
            candidates += 1
            coefficients = tuple(map(reduce, raw))
            if len(set(coefficients)) == 1:
                continue
            certificate = relation_difference(raw, characteristic)
            moved = permute_cycle(coefficients, certificate['first_cycle'])
            difference = tuple(reduce(a - b) for a, b in zip(moved, coefficients))
            moved = permute_cycle(difference, certificate['second_cycle'])
            final = tuple(reduce(a - b) for a, b in zip(moved, difference))
            assert final == certificate['difference']
            assert sum(bool(a) for a in final) == 2 and reduce(sum(final)) == 0
            checks += 1
        rows.append(dict(characteristic=characteristic, coefficient_vectors_considered=candidates,
                         nonconstant_relations_checked=checks,
                         constructor_cycle_differences=2 * checks,
                         independent_cycle_differences=2 * checks))
    return rows


def tail_controls():
    rows = []
    for width in (6, 8, 10):
        p = dimension_bound(width)['prime_tail_width']
        prefix = (width - p,) + (0,) * (width - p - 1)
        count = checks = 0
        for tail in states(p):
            count += 1
            for i in range(p - 1):
                assert literal_gate(prefix + tail, width - p + i) == prefix + literal_gate(tail, i)
                checks += 1
        rows.append(dict(width=width, prime_tail_width=p, enumerated_tail_states=count,
                         gate_identity_checks=checks, independent_literal_gates=2 * checks))
    return rows


def main():
    here = Path(__file__).resolve().parent
    transitivity, primes = transitivity_controls(), prime_controls()
    fields, tails = field_controls(), tail_controls()
    sources = ('gate_group.py', 'gate_group_audit.py', 'test_gate_group.py',
               'gate-group-obstruction.md', 'snaperz.py')
    result = dict(
        scope='Exact shared linear models of all local gates; no bound on a single prescribed-sweep algorithm.',
        literature=dict(theorem='Jordan prime-cycle theorem, as stated in Jones Theorem 1.1',
                        url='https://arxiv.org/pdf/1209.5169'),
        transitivity_controls=transitivity, prime_controls=primes,
        all_field_linear_lemma_controls=fields, prime_tail_controls=tails,
        dimension_bounds=[dimension_bound(n) for n in (5, 7, 16, 31, 35, 50, 64, 69, 128, 1000)],
        totals=dict(
            enumerated_state_records=sum(r['enumerated_states'] for r in transitivity + primes)
                                    + sum(r['enumerated_tail_states'] for r in tails),
            constructor_powered_gate_calls=sum(r['constructor_powered_gate_calls']
                                               for r in transitivity + primes),
            independent_literal_gates=sum(r['independent_literal_gates']
                                          for r in transitivity + primes + tails),
            primitivity_pair_checks=sum(r.get('primitivity_checks', 0) for r in primes),
            primitivity_generator_edges=sum(r.get('primitivity_work', {}).get('generator_edges', 0)
                                             for r in primes),
            nonconstant_linear_relations=sum(r['nonconstant_relations_checked'] for r in fields),
            canonical_orbit_sweeps=0,
        ),
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources},
    )
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()

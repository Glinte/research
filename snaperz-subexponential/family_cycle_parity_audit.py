"""Explicit small permutations checking the binary-width parity formulas."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from arithmetic_return_family import exchange
from family_cycle_parity import family_cycle_parities, total_family_weight
from reflection_fixed_points import algebraic_counts, family_algebraic_counts
from snaperz import states, sweep


PARAMETERS = ((0, 0), (0, 1), (1, 0), (1, 1), (3, 1), (5, 0), (7, 5),
              (15, 15), (31, 435), (-2, 3), (3, -2), (-1, -1),
              (2**50 + 1, -(2**61 + 1)))


def power_table(p, k, work):
    if k < 0:
        inverse = [0] * len(p)
        for i, j in enumerate(p):
            inverse[j] = i
        p, k = inverse, -k
        work['inverse_table_entries'] += len(p)
    result = list(range(len(p)))
    while k:
        if k & 1:
            result = [p[i] for i in result]
            work['table_composition_entries'] += len(p)
        k >>= 1
        if k:
            p = [p[i] for i in p]
            work['table_composition_entries'] += len(p)
    return result


def catalogue(n, parameters=PARAMETERS):
    domain = tuple(states(n))
    ids = {x: i for i, x in enumerate(domain)}
    work = Counter()
    a = [ids[sweep(x)] for x in domain]
    p = [ids[(x[0],) + sweep(x[1:])] for x in domain]
    e = [ids[exchange(x, work)] for x in domain]
    work['ordinary_gate_evaluations'] += len(domain) * max(0, n - 1)
    work['tail_gate_evaluations'] += len(domain) * max(0, n - 2)
    rows = []
    for d, q in parameters:
        pd, aq = power_table(p, d, work), power_table(a, q, work)
        permutation = [pd[aq[j]] for j in e]
        work['family_table_entries'] += len(domain)
        seen, counts, weight_sum = set(), Counter(), 0
        for i in range(len(domain)):
            if i in seen:
                continue
            j, length, weight = i, 0, 0
            while j not in seen:
                seen.add(j)
                length += 1
                weight += domain[j][0] + d + q
                j = permutation[j]
                work['cycle_state_visits'] += 1
            assert j == i
            counts['all_cycles'] += 1
            counts['even_step_cycles'] += length % 2 == 0
            counts['odd_weight_cycles'] += weight % 2
            weight_sum += weight
        expected = family_cycle_parities(n, d, q)
        for key in ('all_cycles', 'even_step_cycles', 'odd_weight_cycles'):
            assert counts[key] % 2 == expected[key + '_mod2']
        assert 1 - 2 * ((len(domain) - counts['all_cycles']) % 2) == expected['permutation_sign']
        assert 1 - 2 * ((len(domain) - counts['all_cycles'] + weight_sum) % 2) == expected['weight_signed_determinant']
        assert weight_sum == total_family_weight(n, d, q)
        rows.append(dict(width=n, d=d, q=q, states=len(domain), counts=dict(counts),
                         total_weight=weight_sum, formula=expected))
    return rows, work


def fixed_count_congruence(limit=400):
    f, h = algebraic_counts(limit)
    c = family_algebraic_counts(limit)
    cases = 0
    for n in range(1, limit + 1):
        for d in (0, 1):
            for q in (0, 1):
                preserved = (c[d][n] + (h if q else f)[n]) // 2
                assert preserved % 2 == family_cycle_parities(n, d, q)['all_cycles_mod2']
                cases += 1
    return cases


def main():
    here = Path(__file__).resolve().parent
    rows, work = [], Counter()
    for n in range(1, 11):
        more, ledger = catalogue(n)
        rows.extend(more)
        work.update(ledger)
    congruence_cases = fixed_count_congruence()
    result = dict(rows=rows, work=dict(work), fixed_count_congruence_cases=congruence_cases,
                  fixed_count_max_width=400,
                  scope='Small audit explicitly enumerates all cycles; the binary-width formula does not.')
    sources = ('family_cycle_parity.py', 'family_cycle_parity_audit.py',
               'test_family_cycle_parity.py', 'arithmetic_return_family.py',
               'reflection_fixed_points.py', 'gate_contraction_sign.py', 'snaperz.py')
    result['source_sha256'] = {name: sha256((here / name).read_bytes()).hexdigest() for name in sources}
    target = here / 'results' / 'family-cycle-parity.json'
    target.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(output=str(target), permutations=len(rows),
                          state_visits=work['cycle_state_visits'],
                          fixed_count_congruence_cases=congruence_cases)))


if __name__ == '__main__':
    main()

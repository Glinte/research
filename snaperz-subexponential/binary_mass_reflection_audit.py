"""Independent mass-shell census, large binary inputs and canonical controls."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import creation_gate_count, injection_power, retiming_word_fast
from crossing_duality import retiming_word
from family_reversal import half_lap_count
from mass_shell_reflections import (MassShellReflections, fixed_counts,
                                    mass_shell_parities, reversible_cycle_count)
from snaperz import sweep
from test_family_reversal import compositions


def integer_record(value):
    return dict(bits=value.bit_length(), sha256=sha256(value.to_bytes(max(1, (value.bit_length()+7)//8), 'big')).hexdigest())


def small_domains():
    fast, reference, constructors, checks, rows = Counter(), Counter(), Counter(), Counter(), []
    table = MassShellReflections(6, constructors)
    for width in range(7):
        for mass in range(17):
            domain = tuple(compositions(width, mass))
            dmap, amap, fixed = {}, {}, {'D': set(), 'H': set()}
            for x in domain:
                before = fast['retiming_gate_evaluations']
                dx = retiming_word_fast(x, fast)
                assert dx == retiming_word(x, reference)
                assert fast['retiming_gate_evaluations'] - before == creation_gate_count(x)
                dmap[x], amap[x] = dx, sweep(x)
                reference['ordinary_gates'] += max(0, width - 1)
                if dx == x:
                    fixed['D'].add(x)
                if inverse_sweep(dx) == x:
                    fixed['H'].add(x)
                reference['H_inverse_gates'] += max(0, width - 1)
                checks['retiming_comparisons'] += 1
            for kind in ('D', 'H'):
                count = table.count(width, mass, kind)
                assert count == table.coefficient_count(width, mass, kind) == len(fixed[kind])
                ranked = {table.rank(x, kind) for x in fixed[kind]}
                assert ranked == set(range(count))
                assert {table.unrank(width, mass, r, kind) for r in range(count)} == fixed[kind]
                checks['fixed_rank_round_trips'] += count
            labels, roots = {}, []
            for x in domain:
                if x in labels:
                    continue
                roots.append(x)
                y = x
                while y not in labels:
                    labels[y] = len(roots) - 1
                    y = amap[y]
                assert y == x
            preserved = sum(labels[dmap[x]] == i for i, x in enumerate(roots))
            assert preserved == reversible_cycle_count(width, mass)
            parity = mass_shell_parities(width, mass)
            assert len(roots) % 2 == parity['all_cycles_mod2']
            assert (-1)**((len(domain)-len(roots)) % 2) == parity['permutation_sign']
            checks['cycles'] += len(roots)
            rows.append(dict(width=width, mass=mass, states=len(domain), D_fixed=len(fixed['D']),
                             H_fixed=len(fixed['H']), cycles=len(roots), preserved_cycles=preserved,
                             exchanged_pairs=(len(roots)-preserved)//2, parity=parity))
    return dict(rows=rows, checks=dict(checks), fast_work=dict(fast),
                reference_work=dict(reference), constructor_work=dict(constructors))


def binary_controls():
    work, rows = Counter(), []
    table = MassShellReflections(100, work)
    for width in (8, 16, 32, 64, 100):
        for mass in (10**20, 10**100, 2**1000, 2**1000+1):
            f, h = fixed_counts(width, mass, work)
            assert (f, h) == (table.coefficient_count(width, mass), table.coefficient_count(width, mass, 'H'))
            rows.append(dict(width=width, mass=mass, D_count=integer_record(f),
                             H_count=integer_record(h), reversible_cycles=integer_record((f+h)//2)))
    rank_rows = []
    for width in (8, 16, 32):
        for mass in (10**100, 10**100+1):
            for kind in ('D', 'H'):
                count = table.count(width, mass, kind)
                for selector, rank in (('first', 0), ('middle', count//2), ('last', count-1)):
                    x = table.unrank(width, mass, rank, kind)
                    assert table.rank(x, kind) == rank and sum(x) == mass and len(x) == width
                    image = retiming_word_fast(x, work)
                    if kind == 'H':
                        image = inverse_sweep(image)
                        work['independent_H_inverse_gates'] += width-1
                    assert image == x
                    rank_rows.append(dict(width=width, mass=mass, kind=kind, selector=selector,
                                          rank=integer_record(rank), state=x))
    retiming_rows, retiming_work = [], Counter()
    for width in (16, 64, 128):
        large = 2**1000
        x = tuple(0 if i % 3 == 1 else large + i*i for i in range(width))
        before = retiming_work['retiming_gate_evaluations']
        dx = retiming_word_fast(x, retiming_work)
        actual = retiming_work['retiming_gate_evaluations'] - before
        assert actual == creation_gate_count(x)
        assert retiming_word_fast(dx, retiming_work) == x
        assert retiming_word_fast(inverse_sweep(x), retiming_work) == sweep(dx)
        assert retiming_word_fast((x[0]+1,)+x[1:], retiming_work) == injection_power(dx, 1)
        retiming_rows.append(dict(width=width, mass_bits=sum(x).bit_length(), actual_gates=actual,
                                  diagonal_gates_required=(sum(x)-1)*(width-1),
                                  state_sha256=sha256(repr(x).encode()).hexdigest(),
                                  image_sha256=sha256(repr(dx).encode()).hexdigest()))
    # This checks both binary dimensions without a width-sized table.
    huge = 2**10000
    assert fixed_counts(huge, 1) == (huge, huge)
    assert mass_shell_parities(huge, huge) == dict(all_cycles_mod2=1, permutation_sign=1)
    return dict(count_rows=rows, supplied_rank_rows=rank_rows, constructor_work=dict(work),
                retiming_rows=retiming_rows, retiming_work=dict(retiming_work),
                binary_width_bits=huge.bit_length(), scope='No large-mass orbit is traversed.')


def ordinary_counter(width):
    x = (width,) + (0,) * (width - 1)
    period, visits = 0, 0
    while True:
        visits += x[-1]
        x = sweep(x)
        period += 1
        if x[0] == width:
            break
    epsilon = visits % 2
    return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-width+1,
                visits=visits, sweeps=period, gates=(width-1)*period)


def canonical_controls():
    rows = []
    for width in (17, 18, 21, 35, 50, 69):
        reference = ordinary_counter(width)
        diagonal = half_lap_count(width)
        creation = half_lap_count(width, retiming_method='creation')
        for key in ('period', 'epsilon', 'pulses'):
            assert reference[key] == diagonal[key] == creation[key]
        for key in ('endpoint', 'meeting', 'family_period', 'midpoint', 'midpoint_rewind', 'elapsed_sweeps'):
            assert diagonal[key] == creation[key]
        rows.append(dict(width=width, reference=reference, diagonal=diagonal, creation=creation))
    return rows


def main():
    here = Path(__file__).resolve().parent
    result = dict(small=small_domains(), binary=binary_controls(), canonical=canonical_controls())
    sources = ('binary_mass_retiming.py', 'mass_shell_reflections.py',
               'binary_mass_reflection_audit.py', 'test_binary_mass_retiming.py',
               'test_mass_shell_reflections.py', 'family_reversal.py', 'crossing_duality.py',
               'arithmetic_return_family.py', 'snaperz.py', 'test_family_reversal.py')
    result['source_sha256'] = {name: sha256((here/name).read_bytes()).hexdigest() for name in sources}
    target = here/'results'/'binary-mass-reflections.json'
    target.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    print(json.dumps(dict(output=str(target), small_checks=result['small']['checks'],
                          large_rank_queries=len(result['binary']['supplied_rank_rows']),
                          canonical=[dict(width=r['width'], old_gates=r['diagonal']['total_gate_evaluations'],
                                          new_gates=r['creation']['total_gate_evaluations']) for r in result['canonical']])))


if __name__ == '__main__':
    main()

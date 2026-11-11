"""Independent forest recursion, physical controls, and compiler comparisons."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from scalar_counter import _advance
from snaperz import catalan_number, states
from terminal_boltzmann import (compile_polynomials, critical_tail, evaluate,
                                path_polynomial)
from terminal_window_counts import compile_windows


def valid_suffix(suffix):
    mass = 0
    for j, value in enumerate(reversed(suffix), 1):
        mass += value
        if value < 0 or mass > j:
            return False
    return True


def forest_probability(z, catalan, work):
    """Direct recursive Catalan-block decomposition; no Doob kernel used.

    A block at least as long as the suffix is counted by the old ballot
    completion formula. A shorter block exposes its preceding separator
    and then a new independent block. Thus even the infinite forest law
    is evaluated by finite exact rational recursion.
    """
    @lru_cache(None)
    def probability(suffix):
        work['forest_queries'] += 1
        if not suffix:
            return Fraction(1)
        if not valid_suffix(suffix):
            return Fraction()
        k, h = len(suffix), len(suffix) - sum(suffix)
        result = ((z ** k if h == 0 else 0) + z ** (k + 1) * catalan ** (h + 2)) / catalan
        for n in range(k):
            work['forest_split_checks'] += 1
            block = suffix[k - n:]
            if suffix[k - n - 1] == 0 and sum(block) == n and valid_suffix(block):
                result += z ** n / catalan * probability(suffix[:k - n - 1])
        return result
    return probability


def audit():
    tables, construction, comparisons = {}, [], Counter()
    for k in range(1, 11):
        current, previous = compile_polynomials(k), compile_windows(k)
        tables[k] = current
        assert current.coefficients == previous.coefficients
        assert current.work['complete_suffixes'] == catalan_number(k + 1)
        for bits in product('01', repeat=k):
            word = ''.join(bits)
            p, q = previous.normal_form(word)
            assert p == ({0: -1} if word == '0' * k else {})
            assert q == {j: c for j, c in enumerate(current.polynomial(word)) if c}
            assert current.count(word, 0) == int(word == '0' * k)
            for n in (1, k, k + 1, 50):
                assert current.count(word, n) == previous.count(word, n)
                comparisons['old_constructor_queries'] += 1
        construction.append(dict(horizon=k, frontier_work=current.work,
                                 previous_work=previous.work,
                                 word_count=len(current.polynomials)))

    # Independently sum actual forward trajectories on every small domain.
    physical, partial = Counter(), {}
    parameters = ((Fraction(1, 3), Fraction(2, 9), Fraction(3, 2)),
                  (Fraction(1, 2), Fraction(1, 4), Fraction(2)))
    for r, z, catalan in parameters:
        partial[z] = {k: Counter() for k in tables}
    for n in range(11):
        observed = {k: Counter() for k in tables}
        for state in states(n):
            physical['states'] += 1
            physical['generated_coordinates'] += n
            x, bits = list(state), []
            for t in range(10):
                bits.append(str(x[-1]) if x else '0')
                if t < 9:
                    _advance(x)
                    physical['sweeps'] += 1
                    physical['gates'] += max(0, n - 1)
            word = ''.join(bits)
            for k in tables:
                observed[k][word[:k]] += 1
        for k, table in tables.items():
            for bits in product('01', repeat=k):
                word = ''.join(bits)
                assert table.count(word, n) == observed[k][word]
                physical['all_width_formula_comparisons'] += 1
                for r, z, catalan in parameters:
                    partial[z][k][word] += observed[k][word] * z ** n / catalan
    mixture = []
    for r, z, catalan in parameters:
        missing = 1 - sum(catalan_number(n) * z ** n / catalan for n in range(11))
        if z == Fraction(1, 4):
            assert missing == critical_tail(10)
        for k, table in tables.items():
            for bits in product('01', repeat=k):
                word = ''.join(bits)
                probability = table.probability(word, z)
                assert partial[z][k][word] <= probability <= partial[z][k][word] + missing
                comparisons['partial_mixture_enclosures'] += 1
        mixture.append(dict(r=str(r), z=str(z), width_cutoff=10, missing_mass=str(missing)))

    # Verify the infinite-block representation by a separate exact recursion.
    forest_work, forest_rows = Counter(), []
    for r in (Fraction(1, 5), Fraction(1, 3), Fraction(1, 2)):
        z, catalan = r * (1 - r), 1 / (1 - r)
        probability = forest_probability(z, catalan, forest_work)
        cases = 0
        for k in range(1, 9):
            for state in states(k + 1):
                suffix = state[1:]
                h = k - sum(suffix)
                assert probability(suffix) == z ** sum(suffix) * evaluate(path_polynomial(h), z)
                cases += 1
        forest_rows.append(dict(r=str(r), z=str(z), suffixes=cases,
                                cache_entries=probability.cache_info().currsize))

    # These are finite-gap controls, not full canonical period constructions.
    gap_work, gap_controls = Counter(), []
    for n in range(2, 65):
        x, word = (1,) * n, '1'
        for t in range(1, 2 * n - 1):
            x = inverse_sweep(x)
            word += str(x[-1])
            gap_work['inverse_sweeps'] += 1
            gap_work['inverse_gates'] += n - 1
        assert word == '1' + '0' * (2 * n - 3) + '1'
        gap_controls.append(dict(width=n, gap=2 * n - 2))

    targets = []
    for word in ('0' * 10, '1' * 10, '1000000001', '1010101010', '1101101101'):
        current = compile_polynomials(10, target=word)
        assert current.polynomial(word) == tables[10].polynomial(word)
        targets.append(dict(word=word, work=current.work, polynomial=current.polynomial(word),
                            critical_probability=str(current.probability(word))))
    return dict(status='verified', construction=construction, constructor_comparisons=dict(comparisons),
                independent_physical_work=dict(physical), finite_mixture_enclosures=mixture,
                independent_forest_work=dict(forest_work), independent_forest_rows=forest_rows,
                canonical_gap_controls=gap_controls, canonical_gap_work=dict(gap_work),
                target_compilations=targets,
                scalar_polynomial_collision={w: tables[len(w)].polynomial(w) for w in ('01', '10', '010', '100')},
                limitations=['full-domain ensemble law, not canonical phase probabilities',
                             'exponential worst-case frontier enumeration',
                             'critical mixture width has infinite expectation',
                             'no claim of convergence of finite-width period distributions',
                             'finite hidden Markov exclusion concerns the ensemble law only',
                             'no subexponential canonical pulse counter'])


if __name__ == '__main__':
    result, source = audit(), Path(__file__).parent
    names = ('terminal_boltzmann.py', 'terminal_boltzmann_audit.py', 'test_terminal_boltzmann.py',
             'terminal_window_counts.py', 'snaperz.py', 'scalar_counter.py', 'arithmetic_return_family.py')
    result['source_sha256'] = {name: sha256((source / name).read_bytes()).hexdigest() for name in names}
    destination = source / 'results' / 'terminal-boltzmann-law.json'
    destination.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(status=result['status'], physical=result['independent_physical_work'],
                          forest=result['independent_forest_work'], result=str(destination)), sort_keys=True))

"""Independent forward controls and complete suffix certificates through k=10."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import random

from arithmetic_return_family import inverse_sweep
from scalar_counter import _advance
from snaperz import catalan_number, states
from terminal_window_counts import boundary_transition, compile_windows, sample_window


GAP_POLYNOMIALS = {
    1: {1: 1, 2: -1}, 2: {2: 1, 3: -1}, 3: {},
    4: {3: 1, 4: -1, 5: -1}, 5: {},
    6: {4: 1, 5: -1, 6: -1, 7: -1}, 7: {},
    8: {5: 1, 6: -1, 7: -1, 8: -2},
    9: {5: 1, 6: -1, 7: -1, 8: -1, 9: -2, 10: -2},
}


def ballot_suffixes(k):
    """Generate from the right, independently of the Catalan-state generator."""
    def visit(backward, mass):
        if len(backward) == k:
            yield tuple(reversed(backward))
            return
        for value in range(len(backward) + 2 - mass):
            yield from visit((*backward, value), mass + value)
    yield from visit((), 0)


def audit():
    tables = {k: compile_windows(k) for k in range(1, 11)}
    verification = Counter()
    construction = []
    for k, table in tables.items():
        independent = defaultdict(Counter)
        # Rebuild all suffixes from their right-hand ballot inequalities.
        # Use full inverse states followed by independent forward gates;
        # never use the constructor's shrinking triangle here.
        for suffix in ballot_suffixes(k):
            h = k - sum(suffix)
            target = (h + 1, *suffix)
            x = target
            verification['suffixes'] += 1
            verification['suffix_coordinates'] += k
            for _ in range(k - 1):
                x = inverse_sweep(x)
                verification['suffix_inverse_sweeps'] += 1
                verification['suffix_inverse_gates'] += k
            x, bits = list(x), []
            for j in range(k):
                bits.append(str(x[-1]))
                if j + 1 < k:
                    _advance(x)
                    verification['suffix_forward_sweeps'] += 1
                    verification['suffix_forward_gates'] += k
            assert tuple(x) == target
            independent[''.join(bits)][h] += 1
        assert dict(independent) == table.coefficients
        assert sum(sum(row.values()) for row in independent.values()) == catalan_number(k + 1)
        assert set(table.small_counts) <= set(table.coefficients)
        words = [''.join(w) for w in product('01', repeat=k)]
        assert sum(table.density(w) for w in words) == 1
        forms = {}
        for word in words:
            p, q = table.normal_form(word)
            # Bounded observation only; the general theorem permits P != 0.
            assert p == ({0: -1} if word == '0' * k else {})
            assert table.density(word) == sum((v * Fraction(1, 4) ** e for e, v in q.items()), Fraction())
            assert 4 ** k % table.density(word).denominator == 0
            assert not table.density(word) or table.density(word) >= Fraction(1, 4 ** k)
            for n in (k + 1, 30, 100):
                assert table.count(word, n) == p.get(n, 0) + sum(
                    value * catalan_number(n - exponent)
                    for exponent, value in q.items() if exponent <= n)
                verification['normal_form_queries'] += 1
            forms[word] = dict(polynomial=p, catalan=q)
        construction.append(dict(horizon=k, work=table.work,
                                 suffix_words=len(table.coefficients),
                                 all_width_words=len(set(table.coefficients) | set(table.small_counts)),
                                 normal_form_sha256=sha256(json.dumps(forms, sort_keys=True).encode()).hexdigest()))

    # Compare every word with complete physical domains, without a cycle
    # catalogue or the constructor's inverse transitions.
    physical = Counter()
    domain_counts = []
    for n in range(1, 12):
        observed = {k: Counter() for k in tables}
        for state in states(n):
            physical['states'] += 1
            physical['generated_coordinates'] += n
            x, bits = list(state), []
            for j in range(10):
                bits.append(str(x[-1]))
                if j < 9:
                    _advance(x)
                    physical['sweeps'] += 1
                    physical['gates'] += n - 1
            word = ''.join(bits)
            for k in tables:
                observed[k][word[:k]] += 1
                physical['word_records'] += 1
        for k, table in tables.items():
            for bits in product('01', repeat=k):
                word = ''.join(bits)
                assert table.count(word, n) == observed[k][word]
                physical['formula_comparisons'] += 1
        domain_counts.append(dict(width=n, states=sum(observed[10].values())))

    for k in range(1, 10):
        for bits in product('01', repeat=k):
            word = ''.join(bits)
            assert sum(tables[k + 1].density(word + a) for a in '01') == tables[k].density(word)
            assert sum(tables[k + 1].density(a + word) for a in '01') == tables[k].density(word)
            verification['two_sided_marginal_checks'] += 1

    gaps = []
    for gap, expected in GAP_POLYNOMIALS.items():
        word, table = '1' + '0' * (gap - 1) + '1', tables[gap + 1]
        p, q = table.normal_form(word)
        assert p == {} and q == expected
        assert table.forbidden(word) == (gap in (3, 5, 7))
        gaps.append(dict(gap=gap, word=word, polynomial=p, catalan=q,
                         suffix_coefficients=table.coefficients.get(word, {}),
                         small_width_counts=table.small_counts.get(word, {}),
                         density=str(table.density(word)), forbidden=table.forbidden(word)))

    x, path = [3, 0, 0, 1, 1], []
    for j in range(10):
        path.append(list(x))
        if j < 9:
            _advance(x)
            verification['witness_sweeps'] += 1
            verification['witness_gates'] += 4
    assert ''.join(str(x[-1]) for x in path) == '1000000001'
    assert path[-1] == [2, 0, 1, 1, 1]
    # The minimal odd-gap witness is foreign, not the canonical width-five orbit.
    root, x, canonical = (5, 0, 0, 0, 0), [5, 0, 0, 0, 0], []
    while tuple(x) not in canonical:
        canonical.append(tuple(x))
        _advance(x)
        verification['canonical_control_sweeps'] += 1
        verification['canonical_control_gates'] += 4
    assert tuple(x) == root and len(canonical) == 13 and tuple(path[0]) not in canonical

    for h in range(100):
        assert sum(boundary_transition(h, a) for a in range(h + 2)) == 1
    sampling, rng = [], random.Random(179)
    for k in (16, 64, 256, 1024):
        work = Counter()
        word = sample_window(k, rng, work)
        assert len(word) == k and set(word) <= {'0', '1'}
        assert all('1' + '0' * (g - 1) + '1' not in word for g in (3, 5, 7))
        assert work['cone_gates'] == k * (k - 1) // 2
        sampling.append(dict(horizon=k, work=dict(work), ones=word.count('1'),
                             word_sha256=sha256(word.encode()).hexdigest(),
                             first_16=word[:16], last_16=word[-16:]))

    return dict(status='verified', construction=construction,
                independent_suffix_verification=dict(verification),
                complete_physical_work=dict(physical), physical_domains=domain_counts,
                short_gap_formulas=gaps, first_odd_nonunit_gap_witness=path,
                witness_on_canonical_width_five_cycle=False,
                pair_densities={w: str(tables[2].density(w)) for w in tables[2].coefficients},
                triple_densities={w: str(tables[3].density(w)) for w in tables[3].coefficients},
                exact_sampler_controls=dict(seed=179, rows=sampling,
                                            statistical_accuracy_claim=False),
                observed_polynomial_cancellation=dict(max_horizon=10,
                    formula='P_w=-1 for the all-zero word; P_w=0 otherwise',
                    proved_for_all_horizons=False),
                limitations=['full Catalan domain, not canonical-cycle statistics',
                             'exponential construction in window length',
                             'no classification of gaps beyond nine',
                             'no assertion excluding all finite Markov orders',
                             'no subexponential canonical pulse counter'])


if __name__ == '__main__':
    result = audit()
    source = Path(__file__).parent
    names = ('terminal_window_counts.py', 'terminal_window_audit.py',
             'test_terminal_window_counts.py', 'scalar_counter.py', 'snaperz.py',
             'arithmetic_return_family.py')
    result['source_sha256'] = {name: sha256((source / name).read_bytes()).hexdigest() for name in names}
    destination = source / 'results' / 'terminal-window-counts.json'
    destination.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(status=result['status'], physical=result['complete_physical_work'],
                          verification=result['independent_suffix_verification'],
                          result=str(destination)), sort_keys=True))

"""Independent cycle, residue-energy, window, and Gram controls."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

from linear_orbit_obstruction import cyclic_rank_over_rationals
from scalar_counter import _advance
from snaperz import catalan_number, states, sweep
from terminal_boltzmann import evaluate
from terminal_correlation import (correlation_polynomials, divisors, gram_floor,
                                  mobius, root_ramp_certificate, spectral_profile)


def check_residue_energy(word, profile, work):
    """Earlier O(p tau(p)) residue constructor; no pair autocorrelations."""
    reference = cyclic_rank_over_rationals(word)
    assert reference['rank'] == profile['spectral_rank']
    expected = {row['order']: Fraction(row['primitive_energy'], len(word) ** 2)
                for row in reference['orders'] if row['primitive_energy']}
    assert expected == profile['order_masses']
    work['residue_input_terms'] += reference['input_terms_scanned']
    work['residue_allocated_cells'] += reference['allocated_residue_entries']
    work['residue_max_array'] = max(work['residue_max_array'], reference['largest_residue_array'])
    work['profiles'] += 1


def frequency_summary(orders):
    angles = sorted({Fraction(j, q) for q in orders for j in range(q) if gcd(j, q) == 1})
    if not angles:
        return dict(orders=[], frequencies=0, maximum_gap=None)
    gaps = [b - a for a, b in zip(angles, angles[1:])] + [1 + angles[0] - angles[-1]]
    return dict(orders=sorted(orders), frequencies=len(angles), maximum_gap=str(max(gaps)))


def positive_ldl(matrix):
    size = len(matrix)
    lower = [[Fraction(int(i == j)) for j in range(size)] for i in range(size)]
    diagonal = []
    for k in range(size):
        pivot = matrix[k][k] - sum(lower[k][j] ** 2 * diagonal[j] for j in range(k))
        assert pivot > 0
        diagonal.append(pivot)
        for i in range(k + 1, size):
            lower[i][k] = (matrix[i][k] - sum(lower[i][j] * lower[k][j] * diagonal[j]
                                             for j in range(k))) / pivot
    return True


def audit():
    polynomials, compiler_work = correlation_polynomials(9)
    physical, spectra, independent = Counter(), Counter(), Counter()
    by_width, supports, union = [], [], set()
    for n in range(11):
        seen, correlations, cycle_count = set(), [0] * len(polynomials), 0
        for source in states(n):
            physical['generated_states'] += 1
            physical['generated_coordinates'] += n
            if source in seen:
                continue
            x, word = list(source), []
            while True:
                state = tuple(x)
                assert state not in seen
                seen.add(state)
                word.append(x[-1] if x else 0)
                _advance(x)
                physical['cycle_sweeps'] += 1
                physical['cycle_gates'] += max(0, n - 1)
                if tuple(x) == source:
                    break
            profile = spectral_profile(word, work=spectra)
            check_residue_energy(word, profile, independent)
            union.update(profile['order_masses'])
            for t in range(len(correlations)):
                correlations[t] += profile['correlation_counts'][t % len(word)]
            cycle_count += 1
        assert len(seen) == catalan_number(n)
        physical['peak_cycle_catalogue_coordinates'] = max(physical['peak_cycle_catalogue_coordinates'], n * len(seen))
        for t, polynomial in enumerate(polynomials):
            expected = sum(a * catalan_number(n - j) for j, a in enumerate(polynomial) if j <= n)
            assert correlations[t] == expected
            physical['polynomial_count_comparisons'] += 1
        by_width.append(dict(width=n, states=len(seen), cycles=cycle_count, correlations=correlations))
        supports.append(dict(cutoff=n, **frequency_summary(union)))

    canonical_work, canonical_spectra, canonical_reference = Counter(), Counter(), Counter()
    canonical = []
    for n in range(1, 25):
        root, x, word = (n,) + (0,) * (n - 1), (n,) + (0,) * (n - 1), []
        for _ in range(10000):
            word.append(x[-1])
            x = sweep(x)
            canonical_work['sweeps'] += 1
            canonical_work['gates'] += n - 1
            if x == root:
                break
        else:
            raise AssertionError('canonical audit cap exhausted')
        profile = spectral_profile(word, work=canonical_spectra)
        check_residue_energy(word, profile, canonical_reference)
        assert word[:n] == [0] * (n - 1) + [1]
        assert profile['terminal_period'] >= n
        canonical.append(dict(width=n, period=len(word), visits=sum(word),
                              terminal_period=profile['terminal_period'], rank=profile['spectral_rank'],
                              order_masses={str(q): str(mass) for q, mass in profile['order_masses'].items()}))

    ramp_work, ramp_reference, ramp_rows = Counter(), Counter(), []
    for n in range(1, 65):
        certificate = root_ramp_certificate(n, ramp_work)
        x, bits = (n,) + (0,) * (n - 1), []
        for t in range(2 * n - 1):
            bits.append(x[-1])
            if t < 2 * n - 2:
                x = sweep(x)
                ramp_reference['sweeps'] += 1
                ramp_reference['gates'] += n - 1
        assert tuple(bits) == certificate['bits']
        inverse = certificate['inverse_coefficients']
        for k in range(n):
            assert sum(bits[n - 1 + j] * inverse[k - j] for j in range(k + 1)) == int(k == 0)
            ramp_reference['inverse_products'] += k + 1
        ramp_rows.append(dict(width=n, determinant=certificate['determinant'], inverse_norm_bound=sum(map(abs, inverse))))

    gram_rows, mixture_rows = [], []
    for r in (Fraction(1, 5), Fraction(1, 3), Fraction(1, 2)):
        z, catalan = r * (1 - r), 1 / (1 - r)
        values = [evaluate(p, z) for p in polynomials]
        for n in range(1, len(values) + 1):
            bound = gram_floor(n, r)
            matrix = [[values[abs(i - j)] - (bound if i == j else 0)
                       for j in range(n)] for i in range(n)]
            assert positive_ldl(matrix)
            gram_rows.append(dict(r=str(r), size=n, eigenvalue_floor=str(bound), shifted_positive_definite=True))
        # The missing contribution is bounded by the omitted terminal-one
        # probability, which is sharper than the whole omitted width mass.
        cutoff = by_width[-1]['width']
        missing_terminal = z * (1 - sum(catalan_number(j) * z ** j / catalan for j in range(cutoff)))
        for t, exact in enumerate(values):
            partial = sum(row['correlations'][t] * z ** row['width'] / catalan for row in by_width)
            assert partial <= exact <= partial + missing_terminal
            mixture_rows.append(dict(r=str(r), lag=t, partial=str(partial), exact=str(exact), tail_bound=str(missing_terminal)))

    density_checks = 0
    for q in range(1, 257):
        units = [j for j in range(1, q + 1) if gcd(j, q) == 1]
        phi, error = len(units), sum(abs(mobius(d)) for d in divisors(q))
        assert 2 * phi ** 2 >= q and error ** 4 <= 64 ** 4 * q
        for a in range(16):
            observed = sum(a * q < 16 * j <= (a + 1) * q for j in units)
            assert abs(Fraction(observed) - Fraction(phi, 16)) <= error
            density_checks += 1

    return dict(status='verified', correlation_polynomials=polynomials, compiler_work=compiler_work,
                physical_work=dict(physical), cycle_spectral_work=dict(spectra),
                independent_residue_work=dict(independent), widths=by_width, support_growth=supports,
                canonical_work=dict(canonical_work), canonical_spectral_work=dict(canonical_spectra),
                canonical_residue_work=dict(canonical_reference), canonical_profiles=canonical,
                ramp_constructor_work=dict(ramp_work), ramp_reference_work=dict(ramp_reference),
                ramp_controls=ramp_rows, gram_controls=gram_rows, mixture_enclosures=mixture_rows,
                density_interval_controls=density_checks,
                limitations=['finite controls do not prove the natural boundary; the all-width argument does',
                             'full stationary Catalan ensemble, not a recurrence theorem for p_n',
                             'every finite-width correlation remains rational',
                             'explicit cycle histories and the exponential cone compiler are charged',
                             'no subexponential canonical counter'])


if __name__ == '__main__':
    result, source = audit(), Path(__file__).parent
    names = ('terminal_correlation.py', 'terminal_correlation_audit.py', 'test_terminal_correlation.py',
             'terminal_boltzmann.py', 'linear_orbit_obstruction.py', 'snaperz.py', 'scalar_counter.py')
    result['source_sha256'] = {name: sha256((source / name).read_bytes()).hexdigest() for name in names}
    destination = source / 'results' / 'terminal-correlation-boundary.json'
    destination.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(status=result['status'], states=result['physical_work']['generated_states'],
                          cycles=sum(row['cycles'] for row in result['widths']),
                          supported_orders=len(result['support_growth'][-1]['orders']),
                          frequencies=result['support_growth'][-1]['frequencies'],
                          result=str(destination)), sort_keys=True))

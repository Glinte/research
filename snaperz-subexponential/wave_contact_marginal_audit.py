"""Independent physical and integer checks of the residue-marginal theorem."""

from collections import Counter
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
from random import Random

from bounded_four_wave import wave_period, wave_state
from contact_lattice import ContactLattice
from contact_product_lattice_audit import lattice_contains
from phase_contact_torsion_audit import contacts, modular_rank
from scalar_counter import _advance
from wave_contact_marginals import CompletePhaseWaves, invert_three_filter


def split(vector, periods):
    offset, result = 0, []
    for period in periods:
        result.append(vector[offset:offset + period])
        offset += period
    return result, vector[-1]


def audit():
    rng = Random(101)
    reference, arithmetic, inverse_work = Counter(), Counter(), Counter()
    components, products = [], []
    for width in range(5, 76):
        period, current = wave_period(width), list(wave_state(width))
        start, seen = tuple(current), set()
        for time in range(period):
            assert tuple(current) not in seen
            seen.add(tuple(current))
            row = contacts(current, reference)
            assert row == (int(time % 3 == 2),) + (0,) * (width - 2) + (1,)
            assert current[-1] == 0 and max(current) <= 4
            _advance(current)
            reference['component_sweeps'] += 1
            reference['component_gates'] += width - 1
        assert tuple(current) == start
        components.append(dict(width=width, period=period, distinct_phases=len(seen)))

    cases = ((5,), (6,), (10,), (5, 5), (6, 8), (5, 12),
             (6, 10), (6, 10, 21), (5, 12, 19), (5, 6, 7))
    for widths in cases:
        form = CompletePhaseWaves(widths)
        current = list(form.state_at())
        start, rows = tuple(current), []
        lattice = ContactLattice(sum(form.periods) + 1)
        for time in range(form.period):
            assert time == 0 or tuple(current) != start
            reference['product_return_coordinates'] += form.width
            actual, offset, groups = contacts(current, reference), 0, []
            for width, period in zip(form.widths, form.periods):
                group = []
                for _ in range(period):
                    block = actual[offset:offset + width]
                    assert block[1:] == (0,) * (width - 2) + (1,)
                    group.append(block[0])
                    offset += width
                groups.append(tuple(group))
            assert tuple(groups) == form.reduced_row(time)
            assert form.contains_reduced(groups, 1)
            row = tuple(value for group in groups for value in group) + (1,)
            rows.append(row)
            lattice.add(sum(value << j for j, value in enumerate(row)))
            _advance(current)
            reference['product_sweeps'] += 1
            reference['product_gates'] += form.width - 1
        assert tuple(current) == start and lattice.rank == form.rank
        checks = 0
        for _ in range(80):
            vector = [0] * len(rows[0])
            for _ in range(5):
                row, coefficient = rng.choice(rows), rng.randrange(-3, 4)
                vector = [a + coefficient * b for a, b in zip(vector, row)]
                arithmetic['candidate_coordinates'] += len(vector)
            for perturb in (False, True):
                candidate = vector.copy()
                if perturb:
                    candidate[rng.randrange(len(candidate))] += rng.choice((-1, 1))
                groups, endpoint = split(candidate, form.periods)
                expected = lattice_contains(candidate, lattice.basis, arithmetic)
                assert form.contains_reduced(groups, endpoint) == expected
                checks += 1
        ranks = {prime: modular_rank(rows, prime, arithmetic) for prime in (2, 3, 5, 7, 11)}
        assert all(rank == form.rank for rank in ranks.values())
        products.append(dict(widths=widths, periods=form.periods, width=form.width,
                             period=form.period, rank=form.rank, free_rank=form.free_rank,
                             membership_checks=checks, modular_ranks=ranks,
                             constructor_work=dict(form.work), integer_basis_work=lattice.work,
                             gcd_coefficients=form.gcd_coefficients))

    for period in range(1, 81):
        if period % 3 == 0:
            continue
        for _ in range(20):
            values = [rng.randrange(-30, 31) for _ in range(period - 1)]
            values.append(-sum(values))
            inverse = invert_three_filter(values)
            assert sum(inverse) == 0
            assert all(inverse[t] + inverse[(t - 1) % period] + inverse[(t - 2) % period] == values[t]
                       for t in range(period))
            inverse_work['words'] += 1
            inverse_work['constructor_recurrence_steps'] += period - 1
            inverse_work['verification_coordinates'] += period

    # Every pair of prime axes is a scope. Pairwise gcds are not a tree:
    # the consistency proof must handle all overlaps, including triangles.
    primes = (2, 5, 11, 17, 23, 29, 41, 47)
    periods = tuple(a * b for i, a in enumerate(primes) for b in primes[:i])
    large = CompletePhaseWaves(tuple((period + 8) // 3 for period in periods))
    expected_rank = 1 + sum(p - 1 for p in primes) + sum(
        (a - 1) * (b - 1) for i, a in enumerate(primes) for b in primes[:i])
    assert large.rank == expected_rank
    coefficients = (2, -3, 5, -1)
    times = (0, 1, 1234, 10**50 + 7)
    words = [large.reduced_row(time) for time in times]
    combined = tuple(tuple(sum(c * word[i][j] for c, word in zip(coefficients, words))
                           for j in range(period)) for i, period in enumerate(periods))
    arithmetic['large_candidate_coordinates'] += 4 * sum(periods)
    assert large.contains_reduced(combined, sum(coefficients))
    for time in times:
        offset = 0
        for width, period in zip(large.widths, large.periods):
            phase = (time + 17) % period
            cut = offset + phase * width + 1
            assert large.contact_coordinate(cut, time) == int((time + phase) % period % 3 == 2)
            offset += width * period
    huge_width = 10**100 + 5
    symbolic = CompletePhaseWaves((huge_width, huge_width + 1))
    a, b = symbolic.periods
    assert symbolic.rank == a + b - gcd(a, b)
    assert symbolic.contact_coordinate(symbolic.width, 10**200) == 1

    here = Path(__file__).resolve().parent
    names = ('wave_contact_marginals.py', 'test_wave_contact_marginals.py',
             'wave_contact_marginal_audit.py', 'bounded_four_wave.py', 'bounded_three.py',
             'contact_lattice.py', 'contact_product_lattice_audit.py',
             'phase_contact_torsion_audit.py', 'scalar_counter.py', 'erasure_marginal_clock.py')
    return dict(result='Complete phase groups of cap-four waves have saturated contact lattices, including noncoprime products',
                component_checks=components, full_product_checks=products,
                filter_inverse_checks=dict(inverse_work), independent_reference_work=dict(reference),
                independent_integer_work=dict(arithmetic),
                large_product=dict(widths=large.widths, periods=large.periods,
                                   width=large.width, period=large.period, rank=large.rank,
                                   free_rank=large.free_rank, head_coordinates=sum(periods),
                                   signed_combination_coefficients=coefficients,
                                   signed_combination_times=times, work=dict(large.work),
                                   physical_sweeps=0, literal_orbit_phases_traversed=0,
                                   formula_contact_rows_constructed=len(times)),
                symbolic_product=dict(widths=symbolic.widths, period=symbolic.period,
                                      width=symbolic.width, rank=symbolic.rank, work=dict(symbolic.work)),
                source_sha256={name: sha256((here / name).read_bytes()).hexdigest() for name in names},
                limitations=[
                    'These silent wave products are nonerodible and do not settle the erodible contact conjecture.',
                    'The primitive periods come from the previously proved wave formula.',
                    'No general canonical period or subexponential counter is constructed.',
                    'Complete phase groups are required for the multi-period membership theorem.',
                    'The temporal filter inverse is an explicit verification helper and is not used by the symbolic constructor.',
                    'Selected-operation counts omit full integer bit costs and exploratory searches.'])


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/wave-contact-marginals.json').write_text(
        json.dumps(result, indent=2) + '\n')
    print('Reference:', result['independent_reference_work'])
    print('Products:', len(result['full_product_checks']))
    print('Large:', {key: result['large_product'][key]
                     for key in ('width', 'period', 'rank', 'head_coordinates', 'work')})

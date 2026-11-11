"""Independent contact rows and exact certificates for the product detour."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from bounded_four_wave import wave_period, wave_state
from bounded_three import NormalForm, TAIL_CYCLES, shield_block
from capped_erodible_catalogue import CYCLES
from contact_lattice import ContactLattice
from contact_product_lattice import capped_three_lattice, find_unit_minor, product_generators
from scalar_counter import _advance


def add_work(target, source):
    for key, value in source.items():
        if key.startswith(('peak_', 'maximum_')):
            target[key] = max(target[key], value)
        else:
            target[key] += value


class Reference:
    def __init__(self):
        self.work = Counter()

    def advance(self, state):
        self.work['literal_sweeps'] += 1
        self.work['literal_gates'] += max(0, len(state) - 1)
        _advance(state)

    def cycle(self, source, period):
        state, rows, seen = list(source), [], set()
        for _ in range(period):
            assert tuple(state) not in seen
            seen.add(tuple(state))
            mass, row = 0, []
            for k, value in enumerate(state, 1):
                mass += value
                assert mass >= k
                row.append(int(mass == k))
            assert mass == len(source)
            self.work['contact_coordinates'] += len(source)
            rows.append(tuple(row))
            self.advance(state)
        assert tuple(state) == source
        return tuple(rows)

    def erasure(self, source, cap):
        state, elapsed = list(source), 0
        while state and elapsed < cap:
            self.work['erasure_sweeps'] += 1
            self.work['erasure_gates'] += len(state) - 1
            _advance(state)
            elapsed += 1
            if state[-1] == 1:
                state.pop()
        assert not state
        return elapsed


def rational_determinant(rows, work):
    """Independent rational elimination; the discovery uses Bareiss."""
    matrix = [list(map(Fraction, row)) for row in rows]
    value = Fraction(1)
    for k in range(len(matrix)):
        pivot = next((i for i in range(k, len(matrix)) if matrix[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            matrix[pivot], matrix[k] = matrix[k], matrix[pivot]
            value = -value
        coefficient = matrix[k][k]
        value *= coefficient
        matrix[k] = [x / coefficient for x in matrix[k]]
        for i in range(k + 1, len(matrix)):
            coefficient = matrix[i][k]
            matrix[i] = [a - coefficient * b for a, b in zip(matrix[i], matrix[k])]
            work['rational_verifier_coordinates'] += len(matrix)
    assert value.denominator == 1
    return int(value)


def lattice_contains(vector, basis, work):
    vector = list(vector)
    for k, pivot in sorted(basis.items()):
        if vector[k] % pivot[k]:
            return False
        coefficient = vector[k] // pivot[k]
        vector = [a - coefficient * b for a, b in zip(vector, pivot)]
        work['membership_coordinates'] += len(vector)
    return not any(vector)


def check_cap_three(form, scalar, work):
    source = form.state_at(0)
    description = capped_three_lattice(source)
    assert description.form == form
    work['description_input_coordinates'] += len(source)
    work['description_basis_coordinates'] += description.rank * len(source)
    if not source:
        assert description.rank == 0
        return description
    rows = scalar.cycle(source, form.period)
    lattice = ContactLattice(len(source))
    for row in rows:
        assert description.contains(row)
        lattice.add(sum(value << k for k, value in enumerate(row)))
    assert description.rank == lattice.rank
    for row in description.basis:
        assert description.contains(row)
        assert lattice_contains(row, lattice.basis, work)
    add_work(work, lattice.work)
    return description


def check_product(left, right, work, actual=None, sample_times=None):
    result = product_generators(left, right)
    add_work(work, result['work'])
    rows, g, p, q = result['rows'], result['gcd'], len(left), len(right)
    for row, witness in zip(rows, result['witnesses']):
        rebuilt = [0] * len(row)
        for t, coefficient in witness:
            assert 0 <= t < result['product_period']
            expected = left[t % p] + right[t % q]
            rebuilt = [a + coefficient * b for a, b in zip(rebuilt, expected)]
            work['witness_coordinates'] += len(row)
        assert tuple(rebuilt) == row
    times = range(result['product_period']) if sample_times is None else sample_times
    for t in times:
        i, j, r = t % p, t % q, t % g
        pieces = [rows[r]]
        if i >= g:
            pieces.append(rows[i])
        if j >= g:
            pieces.append(rows[p + j - g])
        rebuilt = tuple(map(sum, zip(*pieces)))
        assert rebuilt == left[i] + right[j]
        if actual is not None:
            assert rebuilt == actual[t]
        work['reverse_inclusion_coordinates'] += len(rebuilt) * len(pieces)
    digest = sha256()
    for row in rows:
        digest.update(bytes(x + 1 for x in row))
    return {'factor_periods': (p, q), 'gcd': g,
            'factor_widths': (len(left[0]), len(right[0])),
            'product_period': result['product_period'], 'generators': len(rows),
            'generator_sha256': digest.hexdigest(),
            'reverse_inclusion_times': len(times)}


def audit():
    here = Path(__file__).resolve().parent
    classification_path = 'results/capped-erodible-four.json'
    classification = json.loads((here / classification_path).read_text())
    for name, digest in classification['source_sha256'].items():
        assert sha256((here / name).read_bytes()).hexdigest() == digest, name
    assert tuple((r['width'], r['period'], tuple(r['root']), r['terminal_visits'])
                 for r in classification['cap_four']['cycles']) == CYCLES
    scalar, discovery_work, verifier_work = Reference(), Counter(), Counter()
    cap_four, words = [], []
    for width, period, source, visits in CYCLES:
        rows = scalar.cycle(source, period)
        state = list(source)
        for _ in range(period):
            assert max(state) <= 4
            # Separate replay keeps occupancy validation independent of row extraction.
            scalar.advance(state)
        clock = scalar.erasure(source, width * period + 1)
        certificate = find_unit_minor(rows)
        assert certificate['status'] == 'certified'
        selected = [rows[i] for i in certificate['row_indices']]
        value = rational_determinant(selected, verifier_work)
        assert abs(value) == 1 and value == certificate['determinant']
        add_work(discovery_work, certificate['work'])
        cap_four.append({'width': width, 'period': period, 'source': source,
                         'erasure_clock': clock, 'row_indices': certificate['row_indices'],
                         'row_masks': [sum(x << k for k, x in enumerate(row)) for row in selected],
                         'determinant': value, 'discovery_work': certificate['work']})
        words.append(rows)
    print('All 28 cap-four unit minors independently verified', flush=True)

    cap_three_work, rank_histogram, counts = Counter(), Counter(), Counter()
    blocks = [(width, phase) for width in range(4, 9) for phase in range(3)]
    for count in range(3):
        for shields in product(blocks, repeat=count):
            for width, cycle in TAIL_CYCLES.items():
                for phase in range(len(cycle)):
                    description = check_cap_three(NormalForm(shields, width, phase), scalar, cap_three_work)
                    rank_histogram[description.rank] += 1
                    counts[count] += 1
    for phases in product(range(3), repeat=3):
        shields = tuple((4 + i, phase) for i, phase in enumerate(phases))
        for width, cycle in TAIL_CYCLES.items():
            for phase in range(len(cycle)):
                description = check_cap_three(NormalForm(shields, width, phase), scalar, cap_three_work)
                rank_histogram[description.rank] += 1
                counts[3] += 1
    wide = check_cap_three(NormalForm(((9991, 0), (4, 1)), 5, 2), scalar, cap_three_work)
    assert wide.width == 10_000 and wide.rank == 7
    print('Cap-three formula verified on', sum(counts.values()), 'forms and a width-10000 control', flush=True)

    product_work, products = Counter(), []
    left_inputs = [(shield_block(4, 0), 3), (shield_block(4, 1), 3), (wave_state(5), 7)]
    for left_source, p in left_inputs:
        left = scalar.cycle(left_source, p)
        for (_, q, right_source, _), right in zip(CYCLES, words):
            from math import lcm
            actual = scalar.cycle(left_source + right_source, lcm(p, q))
            products.append(check_product(left, right, product_work, actual=actual))

    waves = []
    for width in [*range(5, 41), 336]:
        rows = scalar.cycle(wave_state(width), wave_period(width))
        assert set(rows) == {(0,) * (width - 1) + (1,),
                             (1,) + (0,) * (width - 2) + (1,)}
        waves.append({'width': width, 'period': wave_period(width), 'contact_rank': 2})
        if width == 336:
            large_left = rows
    index = next(i for i, (n, p, _, _) in enumerate(CYCLES) if n == 11 and p == 53)
    large_product = check_product(large_left, words[index], product_work,
                                  sample_times=tuple(53_000 * i // 37 for i in range(37)))
    assert large_product['product_period'] == 53_000 and large_product['generators'] == 1052
    print('Physical products and rank-two waves verified', flush=True)

    sources = ['contact_product_lattice.py', 'test_contact_product_lattice.py',
               'contact_product_lattice_audit.py', 'bounded_three.py', 'bounded_four_wave.py',
               'contact_lattice.py', 'capped_erodible_catalogue.py', 'scalar_counter.py']
    return {
        'result': 'Exact product lattice rule; cap-three rank formula; unit contact minors on every erodible cap-four cycle',
        'cap_four_classification_dependency': {
            'artifact': classification_path,
            'sha256': sha256((here / classification_path).read_bytes()).hexdigest(),
            'verified_source_hashes': classification['source_sha256'],
            'all_width_extinction_level': classification['cap_four']['levels'][-1]['width'],
            'classification_work_reused_not_rerun': classification['cap_four']['work']},
        'cap_four_unit_minors': cap_four, 'minor_discovery_work': dict(discovery_work),
        'independent_minor_verifier_work': dict(verifier_work),
        'cap_three': {'forms': sum(counts.values()), 'counts_by_shield_number': dict(counts),
                      'rank_histogram': dict(rank_histogram), 'work': dict(cap_three_work),
                      'wide_control': {'width': wide.width, 'rank': wide.rank,
                                       'ordinary_period': wide.form.period}},
        'physical_product_controls': products, 'wave_controls': waves,
        'large_product_control': large_product, 'product_work': dict(product_work),
        'all_fresh_scalar_work': dict(scalar.work),
        'source_sha256': {name: sha256((here / name).read_bytes()).hexdigest() for name in sources},
        'limitations': [
            'The general erodible contact-lattice and period-versus-width conjectures remain open.',
            'Cap-four all-width completeness uses the existing verified classification, whose source hashes are checked.',
            'The cap is required around the entire ordinary orbit, not merely at the input.',
            'The product rule assumes independent blocks and explicitly supplied factor histories.',
            'The large product verifies both generator inclusions algebraically; its 53000-step physical orbit is not replayed.',
            'Unit-minor search is capped and incomplete on arbitrary matrices; only positive certificates are used.',
            'Work ledgers count selected operations, not complete bit complexity or memory.',
            'No subexponential canonical pulse counter or broad canonical impossibility is proved.']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')

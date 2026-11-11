"""Exact audits for the dimension-versus-survivors power-filter trade-off.

The hash controls act on supplied witness labels. They are not constructors
for a universal physical filter or a canonical counting algorithm.
"""

from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
from random import Random


def matrix_rank(matrix, prime=0, work=None):
    """Exact Gaussian elimination over Q, or a supplied prime field."""
    if type(prime) is not int or prime < 0 or prime == 1:
        raise ValueError('zero or a prime field characteristic required')
    if prime and any(prime % d == 0 for d in range(2, int(prime**0.5)+1)):
        raise ValueError('field characteristic must be prime')
    rows = [list(row) for row in matrix]
    columns = len(rows[0]) if rows else 0
    if any(len(row) != columns for row in rows):
        raise ValueError('rectangular matrix required')
    if prime:
        if any(type(value) is not int for row in rows for value in row):
            raise ValueError('integer entries required for the finite-field audit')
        rows = [[value % prime for value in row] for row in rows]
    else:
        rows = [[Fraction(value) for value in row] for row in rows]
    if work is not None:
        work['rank_calls'] = work.get('rank_calls', 0)+1
        work['matrix_entries_loaded'] = work.get('matrix_entries_loaded', 0)+len(rows)*columns
    rank = 0
    for column in range(columns):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        scale = pow(rows[rank][column], -1, prime) if prime else 1/rows[rank][column]
        for j in range(column, columns):
            rows[rank][j] *= scale
            if prime:
                rows[rank][j] %= prime
        for i in range(rank+1, len(rows)):
            factor = rows[i][column]
            if not factor:
                continue
            for j in range(column, columns):
                rows[i][j] -= factor*rows[rank][j]
                if prime:
                    rows[i][j] %= prime
            if work is not None:
                work['elimination_entry_updates'] = work.get('elimination_entry_updates', 0)+columns-column
        rank += 1
        if rank == len(rows):
            break
    return rank


def survivor_report(matrix, work=None):
    rows = [list(row) for row in matrix]
    n = len(rows)
    if not n or any(len(row) != n for row in rows):
        raise ValueError('nonempty square acceptance matrix required')
    if any(type(value) is not int or value not in (0, 1) for row in rows for value in row):
        raise ValueError('Boolean integer acceptance matrix required')
    if any(rows[i][i] != 1 for i in range(n)):
        raise ValueError('sound diagonal required')
    total = sum(map(sum, rows))
    maximum = max(map(sum, rows))
    rational_rank = matrix_rank(rows, work=work)
    assert rational_rank*total >= n*n
    ranks = {}
    for prime in (2, 3, 5):
        rank = matrix_rank(rows, prime, work)
        assert rank*(2*total-n) >= n*n
        assert rank*maximum >= n
        ranks[str(prime)] = rank
    return {'size': n, 'accepted_pairs': total, 'false_positive_pairs': total-n,
            'average_survivors': [Fraction(total, n).numerator, Fraction(total, n).denominator],
            'maximum_survivors': maximum, 'rational_rank': rational_rank,
            'finite_field_ranks': ranks, 'real_bound_is_tight': rational_rank*total == n*n}


def binary_rank(width, rows):
    if type(width) is not int or width < 1:
        raise ValueError('positive binary width required')
    basis = {}
    for row in rows:
        if type(row) is not int or not 0 <= row < (1 << width):
            raise ValueError('row mask outside the supplied binary width')
        while row:
            pivot = row.bit_length()-1
            if pivot in basis:
                row ^= basis[pivot]
            else:
                basis[pivot] = row
                break
    return len(basis)


def hash_value(label, rows):
    return sum(((label & row).bit_count() & 1) << i for i, row in enumerate(rows))


def hash_profile(width, rows):
    rows = tuple(rows)
    rank = binary_rank(width, rows)
    n, q = 1 << width, 1 << rank
    size = n//q
    return {'bits': width, 'row_tests': len(rows), 'independent_tests': rank,
            'labels': str(n), 'represented_dimension': str(q),
            'survivors_per_label': str(size),
            'false_positive_pairs': str(n*(size-1)),
            'dimension_times_survivors': str(q*size),
            'explicit_label_enumeration': False}


def explicit_hash_matrix(width, rows):
    if type(width) is not int or not 1 <= width <= 8:
        raise ValueError('explicit matrix audit is capped at eight bits')
    rows = tuple(rows)
    binary_rank(width, rows)
    values = [hash_value(label, rows) for label in range(1 << width)]
    return [[int(a == b) for b in values] for a in values]


def collision_audit(width, output_bits):
    """Enumerate all full-row-rank maps only at widths up to four."""
    if type(width) is not int or type(output_bits) is not int or not 1 <= output_bits <= width <= 4:
        raise ValueError('require 1<=output_bits<=width<=4')
    n = 1 << width
    tested = full_rank = 0
    collisions = [0]*n
    for rows in product(range(n), repeat=output_bits):
        tested += 1
        if binary_rank(width, rows) != output_bits:
            continue
        full_rank += 1
        for difference in range(1, n):
            collisions[difference] += int(hash_value(difference, rows) == 0)
    probability = Fraction((1 << (width-output_bits))-1, n-1)
    assert all(Fraction(value, full_rank) == probability for value in collisions[1:])
    return {'bits': width, 'output_bits': output_bits,
            'row_matrices_tested': tested, 'full_rank_maps': full_rank,
            'nonzero_difference_checks': full_rank*(n-1),
            'collision_probability': [probability.numerator, probability.denominator],
            'collision_counts': collisions[1:]}


def exhaustive_small_matrices(work):
    summaries = []
    for n in range(1, 5):
        positions = [(i, j) for i in range(n) for j in range(n) if i != j]
        histogram, tight = Counter(), 0
        for bits in product((0, 1), repeat=len(positions)):
            matrix = [[int(i == j) for j in range(n)] for i in range(n)]
            for (i, j), bit in zip(positions, bits):
                matrix[i][j] = bit
            report = survivor_report(matrix, work)
            histogram[str(report['rational_rank'])] += 1
            tight += report['real_bound_is_tight']
        summaries.append({'size': n, 'sound_matrices_checked': 1 << len(positions),
                          'rational_rank_histogram': dict(sorted(histogram.items())),
                          'tight_real_bound_count': tight})
    return summaries


def physical_control(work):
    from filtered_power_rank import rank_witness, verify
    records = [rank_witness(bits) for bits in product((0, 1), repeat=2)]
    physical_work = Counter()
    for row in records:
        physical_work.update(verify(row))
        physical_work.update(row['construction_work'])
    for i, row in enumerate(records):
        for j, column in enumerate(records):
            source = row['input_head']+column['input_tail']
            target = row['output_head']+column['output_tail']
            assert source == row['input_head']+row['input_tail']
            assert target == column['output_head']+column['output_tail']
            assert (target == row['output_head']+row['output_tail']) == (i == j)
    controls = []
    for rows in ((), (1,), (1, 1), (1, 2)):
        report = survivor_report(explicit_hash_matrix(2, rows), work)
        assert report['real_bound_is_tight']
        controls.append({'rows': list(rows), **report})
    return {'bits': 2, 'physical_width': records[0]['width'],
            'power': records[0]['power'], 'cross_pairs': 16,
            'scope': 'Hashes on supplied witness labels, not universal physical filters',
            'hash_controls': controls, 'physical_verification_work': dict(physical_work)}


def audit():
    work = {}
    exhaustive = exhaustive_small_matrices(work)
    rng = Random(20261108)
    random_controls = []
    for n in (6, 9, 12):
        for numerator in (1, 3, 7):
            for _ in range(6):
                matrix = [[int(i == j or rng.randrange(8) < numerator)
                           for j in range(n)] for i in range(n)]
                random_controls.append(survivor_report(matrix, work))
    hashes = []
    for width in range(1, 6):
        for t in range(width+1):
            rows = tuple(1 << j for j in range(t))
            report = survivor_report(explicit_hash_matrix(width, rows), work)
            assert report['rational_rank'] == 1 << t
            assert report['maximum_survivors'] == 1 << (width-t)
            assert report['real_bound_is_tight']
            hashes.append({'bits': width, 'row_masks': list(rows), **report})
    physical = physical_control(work)
    return {
        'theorem': 'On N combined-promise power witnesses, every sound Boolean spatial filter of real dimension D has D*average_survivors>=N; over any field D*(2*average_survivors-1)>=N',
        'exhaustive_controls': exhaustive,
        'nonsymmetric_random_controls': random_controls,
        'tight_hash_controls': hashes,
        'collision_probability_controls': [collision_audit(width, t)
                                           for width in range(1, 5) for t in range(1, width+1)],
        'large_symbolic_controls': [
            hash_profile(128, [1 << j for j in range(8)]),
            hash_profile(128, [1 << j for j in range(8)]*128),
            hash_profile(128, [1 << j for j in range(64)]),
            hash_profile(1024, [1 << j for j in range(16)]+[65535]*1000),
        ],
        'physical_witness_control': physical,
        'exact_rank_work': work,
        'work_scope': 'Rank calls, matrix entries loaded, and elimination entry updates are counted, not CPU or bit-operation bounds. Hash-map enumeration and collision checks are reported separately. Large symbolic controls enumerate no labels.',
        'limitations': [
            'The final acceptance predicate must have the stated spatial linear representation.',
            'The enumeration bound charges all surviving endpoints, not an early-stopping verifier.',
            'The universal compiler and its distribution are shared across queries.',
            'No canonical-membership or general scalar-counting lower bound is claimed.',
        ],
    }


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2)+'\n')

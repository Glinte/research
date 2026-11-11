"""Finite arithmetic and representation controls, not a theorem prover.

No canonical period is traversed. Small whole-domain permutation tables
are explicitly charged; the large-width bounds use the existing group
certificate and the two external theorems cited in the proof note.
"""

import hashlib
from itertools import permutations
import json
from math import factorial
from pathlib import Path

from algebraic_matrix_core import (
    alternating_core_bound, implicit_three_point_control, jordan_excludes,
    matmul, matvec, projective_normalize, shared_matrix_core_bound,
    simplex_apply, simplex_point, symmetric_power, veronese,
)
from common_reversal import inverse_permutation
from snaperz import states, sweep
from sweep_tail_group import tail_sweep


def factorial_controls():
    facts = [factorial(n) for n in range(223)]
    checks = 0
    for degree in range(5, 201):
        for dimension in range(1, 221):
            assert jordan_excludes(degree, dimension) == (
                facts[degree] > 2*facts[max(dimension, 72)+1])
            checks += 1
    huge = 10**1000
    bound = alternating_core_bound(huge)
    assert bound['matrix_degree_at_least'] == huge-1
    assert jordan_excludes(huge, huge-2)
    assert not jordan_excludes(huge, huge-1)
    assert alternating_core_bound(73)['matrix_degree_at_least'] is None
    assert alternating_core_bound(74)['matrix_degree_at_least'] == 73
    return dict(literal_factorial_comparisons=checks,
                largest_literal_factorial_argument=222,
                compact_degree_decimal_digits=1001,
                compact_case_factorials_materialized=False)


def simplex_controls(max_width=7):
    domain_count = table_entries = endpoint_checks = word_checks = gate_calls = 0
    for width in range(3, max_width+1):
        domain = tuple(states(width))
        index = {x: i for i, x in enumerate(domain)}
        tables = tuple(tuple(index[action(x)] for x in domain)
                       for action in (sweep, tail_sweep))
        inverse = tuple(inverse_permutation(p) for p in tables)
        domain_count += len(domain)
        table_entries += 2*len(domain)
        gate_calls += (2*width-3)*len(domain)
        for i in range(len(domain)):
            point = simplex_point(i, len(domain))
            for p, scalar in zip(tables, (2, 3)):
                actual = simplex_apply(p, point, scalar)
                expected = simplex_point(p[i], len(domain))
                assert actual == tuple(scalar*x for x in expected)
                assert projective_normalize(actual) == projective_normalize(expected)
                endpoint_checks += 1
            # Mixed signs test the group action, not just the generators.
            vector, label = point, i
            word = (tables[0], inverse[1], tables[0], tables[1], inverse[0])
            for p in word:
                vector, label = simplex_apply(p, vector), p[label]
            assert vector == simplex_point(label, len(domain))
            word_checks += 1

    vector_checks = 0
    for p in permutations(range(3)):
        for q in permutations(range(3)):
            pq = tuple(p[q[i]] for i in range(3))
            for v in ((0, 0), (1, 0), (0, 1), (2, -3), (-5, 7)):
                assert simplex_apply(p, simplex_apply(q, v)) == simplex_apply(pq, v)
                vector_checks += 1

    # A supplied five-cycle, not a discovered Snaperz period. Its scaled
    # matrix has fifth power 32 I and hence infinite order in characteristic 0.
    cycle = (1, 2, 3, 4, 0)
    for i in range(5):
        original = simplex_point(i, 5)
        point = original
        for _ in range(5):
            point = simplex_apply(cycle, point, 2)
        assert point == tuple(32*x for x in original)
    return dict(maximum_width=max_width, catalan_states_constructed=domain_count,
                primitive_table_entries_constructed=table_entries,
                primitive_table_gate_calls=gate_calls,
                scaled_projective_endpoint_checks=endpoint_checks,
                signed_word_checks=word_checks,
                arbitrary_vector_composition_checks=vector_checks,
                supplied_five_cycle_scalar_power=32,
                canonical_periods_computed=0)


def symmetric_controls():
    u, v = ((0, -1), (1, -1)), ((0, 1), (1, 0))
    matrices = (u, v, ((1, 1), (0, 1)), ((2, 1), (1, 1)))
    product_checks = evaluation_checks = permutation_checks = 0
    for degree in range(9):
        for first in matrices:
            for second in matrices:
                assert symmetric_power(matmul(first, second), degree) == matmul(
                    symmetric_power(first, degree), symmetric_power(second, degree))
                product_checks += 1
            for point in ((1, 0), (0, 1), (-1, -1), (2, -3)):
                assert matvec(symmetric_power(first, degree), veronese(point, degree)) == (
                    veronese(matvec(first, point), degree))
                evaluation_checks += 1
        if degree % 2:
            images = tuple(veronese(simplex_point(i, 3), degree) for i in range(3))
            assert len(set(images)) == 3
            for matrix, p in ((u, (1, 2, 0)), (v, (1, 0, 2))):
                for i in range(3):
                    assert matvec(symmetric_power(matrix, degree), images[i]) == images[p[i]]
                    permutation_checks += 1
    implicit = implicit_three_point_control(10**12+1)
    assert implicit['feature_coordinates_materialized'] == 0
    return dict(matrix_product_checks=product_checks,
                veronese_evaluation_checks=evaluation_checks,
                three_point_permutation_checks=permutation_checks,
                huge_implicit_control=implicit)


def nonperiodic_control():
    matrix = ((1, 1), (0, 1))
    supplied_period = 10**60+7
    checks = 0
    for time in (0, 1, 7, supplied_period-1, supplied_period, 10**100):
        point = (time, 1)
        assert matvec(matrix, point) == (time+1, 1)
        assert (time+supplied_period) % supplied_period == time % supplied_period
        assert (time+supplied_period, 1) != point
        checks += 1
    return dict(checks=checks, period_is_supplied=True, finite_latent_orbit=False,
                snaperz_period_discovered=False)


def audit():
    here = Path(__file__).resolve().parent
    sources = ('algebraic_matrix_core.py', 'algebraic_matrix_core_audit.py',
               'test_algebraic_matrix_core.py', 'algebraic-matrix-core-obstruction.md',
               'common_reversal.py', 'sweep_tail_group.py', 'gate_group.py', 'snaperz.py')
    return dict(
        theorem_scope='Shared nonconstant full-domain A/P encoding under a regular complex algebraic group action; base matrix degree at least C_n-1 when alternating containment and C_n>=74 hold.',
        external_theorems=['Borel--Serre Lemma 5.11 (1964)',
                           'Collins characteristic-zero Jordan bound (2007)'],
        factorial_comparison=factorial_controls(),
        width_certificates=[shared_matrix_core_bound(n) for n in (5, 6, 7, 11, 16, 50, 69, 128, 512)],
        simplex_representations=simplex_controls(),
        symmetric_representations=symmetric_controls(),
        nonperiodic_escape=nonperiodic_control(),
        source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in sources},
        limitations=[
            'Finite audits do not prove either external theorem or the all-width group theorem.',
            'Inconclusive sufficient group tests produce no claimed bound.',
            'A-only, canonical-only, nonalgebraic and nonperiodic latent models remain outside the contract.',
            'This is a matrix-degree obstruction, not a lower bound for arbitrary succinct matrices or canonical counting.',
            'No accelerated return computation or canonical period is constructed.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')

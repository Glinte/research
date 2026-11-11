"""Exact bounded audits for global power degrees and finite-domain escapes."""

from fractions import Fraction
import hashlib
from itertools import permutations
import json
from math import factorial
from pathlib import Path

from algebraic_membership import Poly
from polynomial_group_model import _gate, polynomial_lift
from polynomial_power_obstruction import (
    ambient_power_bound, compose, degree, lift_polynomials, pair_polynomials,
    scalar_certificate, symbolic_line_trace, univariate,
)


def interpolate(points, values):
    """Literal Lagrange construction, used only for small audit tables."""
    x = Poly.variable(1, 0)
    result = x.coerce(0)
    for i, (point, value) in enumerate(zip(points, values)):
        term = x.coerce(value)
        for j, other in enumerate(points):
            if i != j:
                term *= (x - other) * Fraction(1, point - other)
        result += term
    return result


def conjugacy_check(forward, backward):
    x, y = Poly.variable(2, 0), Poly.variable(2, 1)
    first, second = lift_polynomials(forward, backward, x, y - compose(forward, x))
    second += compose(forward, first)
    assert first == y and second == x + compose(forward - backward, y)


def permutation_controls(max_points=5):
    count = noninvolutions = involutions = entries = degree_checks = 0
    for size in range(2, max_points + 1):
        points = tuple(range(size))
        for permutation in permutations(points):
            inverse = [None] * size
            for i, j in enumerate(permutation):
                inverse[j] = i
            forward, backward = interpolate(points, permutation), interpolate(points, inverse)
            record = scalar_certificate(forward, backward, points, permutation)
            conjugacy_check(forward, backward)
            count += 1
            entries += size
            if record['involution']:
                involutions += 1
                assert forward == backward
                continue
            noninvolutions += 1
            rows, _, _ = symbolic_line_trace(forward, backward, 2)
            a, b, m = (record[key] for key in ('forward_degree', 'backward_degree', 'difference_degree'))
            for row in rows:
                t = row['step']
                assert row['first_degree'] == a * m ** (t - 1)
                assert row['second_degree'] == a * b * m ** (t - 1)
                assert row['cumulative_terminal_degree'] == (1 if t == 1 else a * m ** (t - 2))
                degree_checks += 3
    return dict(finite_permutations=count, noninvolutions=noninvolutions,
                involutions=involutions, input_permutation_entries=entries,
                interpolation_point_values=2 * entries, exact_iterate_degree_checks=degree_checks,
                full_polynomial_conjugacy_checks=count)


def gate_polynomial_controls(max_width=20):
    values = degrees = 0
    for width in range(2, max_width + 1):
        for mass in (0, 3, Fraction(7, 2)):
            forward, backward = pair_polynomials(width, mass)
            assert degree(forward) == width + 1
            assert degree(backward) == degree(forward - backward) == 2 * width + 1
            assert forward.terms[(width + 1,)] == Fraction((-1) ** width, factorial(width - 1))
            assert backward.terms[(2 * width + 1,)] == Fraction((-1) ** width, factorial(width) ** 2)
            for point in (Fraction(-1), Fraction(0), Fraction(1, 2), Fraction(2)):
                assert forward.evaluate((point,)) == _gate(point, mass - point, width, False)[0]
                assert backward.evaluate((point,)) == _gate(point, mass - point, width, True)[0]
                values += 2
            degrees += 3
    return dict(exact_gate_value_checks=values, polynomial_degree_checks=degrees,
                leading_coefficient_checks=2 * degrees // 3)


def restricted_iterate_controls():
    results = []
    for width, steps in ((2, 3), (3, 2), (4, 2), (5, 1)):
        forward, backward = pair_polynomials(width)
        rows, _, _ = symbolic_line_trace(forward, backward, steps)
        for row in rows:
            t, base = row['step'], 2 * width + 1
            assert row['first_degree'] == (width + 1) * base ** (t - 1)
            assert row['second_degree'] == (width + 1) * base ** t
            assert row['cumulative_terminal_degree'] == (1 if t == 1 else (width + 1) * base ** (t - 2))
        results.append(dict(width=width, steps=steps, expanded_line_checks=rows))
    return results


def invariant_plane_controls(max_width=8):
    runs = calls = maximum_bits = 0
    for width in range(2, max_width + 1):
        zero = (0,) * (width - 2)
        for mass in (0, 3):
            forward, backward = pair_polynomials(width, mass)
            for initial in ((Fraction(1, 2), Fraction(-1, 3)), (Fraction(1), Fraction(0))):
                u, v = initial
                point = (zero + (u, mass - u), zero + (v, -v))
                for _ in range(2):
                    new_u = v + forward.evaluate((u,))
                    new_v = u - backward.evaluate((new_u,))
                    point = polynomial_lift(*point)
                    assert point == (zero + (new_u, mass - new_u), zero + (new_v, -new_v))
                    u, v = new_u, new_v
                    maximum_bits = max(maximum_bits, *(max(abs(a.numerator).bit_length(), a.denominator.bit_length())
                                                       for register in point for a in register))
                    calls += 1
                runs += 1
    return dict(plane_initial_conditions=runs, full_vector_lift_calls=calls,
                maximum_returned_rational_bits=maximum_bits)


def scope_controls():
    x, y = Poly.variable(2, 0), Poly.variable(2, 1)
    involution = univariate((1, -2, 1))
    first = lift_polynomials(involution, involution, x, y)
    second = lift_polynomials(involution, involution, *first)
    assert second == (x, y)
    record = scalar_certificate(involution, involution, (0, 1), (1, 0))
    assert not record['noninvolution_obstruction_certified']

    forward = univariate((1, Fraction(5, 2), Fraction(-3, 2)))
    backward = univariate((2, Fraction(-7, 2), Fraction(3, 2)))
    record = scalar_certificate(forward, backward, (0, 1, 2), (1, 2, 0))
    assert record['noninvolution_obstruction_certified']
    rows, _, _ = symbolic_line_trace(forward, backward, 4)
    assert [row['second_degree'] for row in rows] == [4, 8, 16, 32]
    for initial in (0, 1, 2):
        u, v = Fraction(initial), Fraction(0)
        for t in range(1, 4):
            first = v + forward.evaluate((u,))
            second = u - backward.evaluate((first,))
            u, v = first, second
            assert (u, v) == (Fraction((initial + t) % 3), 0)
        assert (u, v) == (initial, 0)

    # Check the actual affine shear lift on all nine points over F_3.
    finite_field_states = 0
    for initial_x in range(3):
        for initial_y in range(3):
            u, v = initial_x, initial_y
            for t in range(1, 7):
                first = (v + u + 1) % 3
                second = (u - (first - 1)) % 3
                u, v = first, second
                if initial_y == 0:
                    assert v == 0
                    assert (u == initial_x) == (t % 3 == 0)
            assert (u, v) == (initial_x, initial_y)
            finite_field_states += 1
    return dict(nonlinear_involution_degree=2, global_square_identity_checked=True,
                rational_three_cycle=record, rational_three_cycle_ambient_degrees=[4, 8, 16, 32],
                finite_domain_period=3, finite_domain_power_rule='(label + horizon % 3) % 3',
                finite_field_scope_control='Over F_3 the same cycle has f(x)=x+1 and g(x)=x-1.',
                finite_field_states_checked=finite_field_states,
                finite_field_global_sixth_power_identity=True,
                snaperz_period_inferred=False)


def bound_controls():
    checks = 0
    for width in range(2, 17):
        for steps in range(1, 9):
            row = ambient_power_bound(width, steps)
            full = (width + 1) * (2 * width + 1) ** steps
            terminal = (width + 1) * (2 * width + 1) ** (steps - 1)
            assert row['full_iterate_gates_at_least'] <= (full - 1).bit_length()
            assert row['terminal_at_horizon_gates_at_least'] <= (terminal - 1).bit_length()
            if steps >= 2:
                cumulative = (width + 1) * (2 * width + 1) ** (steps - 2)
                assert row['cumulative_terminal_gates_at_least'] <= (cumulative - 1).bit_length()
            checks += 1
    return dict(small_integer_bound_checks=checks,
                supplied_horizon_controls=[ambient_power_bound(width, 1 << width) for width in (2, 3, 16, 50, 69, 128)])


def audit():
    here = Path(__file__).resolve().parent
    sources = ('polynomial_power_obstruction.py', 'polynomial_power_audit.py', 'test_polynomial_power.py',
               'polynomial-power-obstruction.md', 'polynomial_group_model.py', 'algebraic_membership.py')
    return dict(
        scope='Linear-in-horizon arithmetic-circuit lower bounds for exact global polynomial shear-lift powers and specified ambient aggregates.',
        permutation_controls=permutation_controls(), gate_polynomial_controls=gate_polynomial_controls(),
        restricted_iterate_controls=restricted_iterate_controls(),
        invariant_plane_controls=invariant_plane_controls(), scope_controls=scope_controls(),
        bound_controls=bound_controls(), snaperz_canonical_periods_computed=0,
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources},
        limitations=[
            'Global rational-function identity is essential; agreement only on encoded points is outside the bound.',
            'The Snaperz invariant plane uses the implemented uniform polynomial gate extensions.',
            'Only bounded audit polynomials are expanded; large-horizon degree bounds remain factored.',
            'The proof does not establish exponential growth of p_n or rule out implicit finite-domain aggregation.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')

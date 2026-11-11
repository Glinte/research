"""Audit the finite-group bound and its compact infinite-order scope control."""

from dataclasses import dataclass
from fractions import Fraction
import hashlib
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from polynomial_group_model import (
    _gate, _lift, active_jacobian_block, alternating_dimension_bound,
    factorial_v3, minkowski_three, polynomial_lift, shared_polynomial_bound,
)
from snaperz import states, sweep
from sweep_tail_group import tail_sweep


@dataclass(frozen=True)
class Dual:
    """Exact first-order dual numbers for differentiating the actual circuit."""
    value: Fraction
    tangent: Fraction = Fraction(0)

    def __post_init__(self):
        object.__setattr__(self, 'value', Fraction(self.value))
        object.__setattr__(self, 'tangent', Fraction(self.tangent))

    @staticmethod
    def coerce(other):
        return other if isinstance(other, Dual) else Dual(other)

    def __add__(self, other):
        other = self.coerce(other)
        return Dual(self.value + other.value, self.tangent + other.tangent)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.value, -self.tangent)

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return self.coerce(other) + -self

    def __mul__(self, other):
        other = self.coerce(other)
        return Dual(self.value * other.value,
                    self.tangent * other.value + self.value * other.tangent)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        return Dual(self.value / other.value,
                    (self.tangent * other.value - self.value * other.tangent) / other.value ** 2)


def literal_three_valuation(number):
    value = 0
    while number and number % 3 == 0:
        value += 1
        number //= 3
    return value


def arithmetic_controls(max_degree=512):
    required = 0
    degrees = 0
    for degree in range(1, max_degree + 1):
        required += literal_three_valuation(degree)
        assert factorial_v3(degree) == required
        if degree >= 5:
            record = alternating_dimension_bound(degree)
            bound = record['rational_dimension_at_least']
            assert minkowski_three(bound - 1) < required <= minkowski_three(bound)
            degrees += 1
    capacities = 0
    for dimension in range(2 * max_degree + 1):
        denominator, independent = 2, 0
        while denominator <= dimension:
            independent += dimension // denominator
            denominator *= 3
        assert minkowski_three(dimension) == independent
        capacities += 1
    return dict(factorial_valuations=max_degree, minimal_dimension_bounds=degrees,
                independent_minkowski_sums=capacities)


def gate_controls(max_bound=12):
    pairs = 0
    for bound in range(1, max_bound + 1):
        for left in range(bound + 1):
            for right in range(bound + 1 - left):
                forward = ((left, right) if left == 0 else
                           (right + 1, 0) if left == 1 else (left - 1, right + 1))
                backward = ((left, right) if left == 0 else
                            (1, left - 1) if right == 0 else (left + 1, right - 1))
                assert _gate(left, right, bound, False) == forward
                assert _gate(left, right, bound, True) == backward
                pairs += 1
    return dict(integer_pairs=pairs, forward_and_inverse_checks=2 * pairs)


def encoded_controls(max_width=8):
    rows = []
    for width in range(1, max_width + 1):
        checked = 0
        zero = (0,) * width
        for state in states(width):
            expected = (sweep(state), inverse_sweep(state), tail_sweep(state),
                        (state[0],) + inverse_sweep(state[1:]))
            for tail in (False, True):
                for inverse in (False, True):
                    target = expected[2 * int(tail) + int(inverse)]
                    assert polynomial_lift(state, zero, inverse=inverse, tail=tail) == (target, zero)
            checked += 1
        rows.append(dict(width=width, catalan_states=checked, encoded_update_checks=4 * checked,
                         coordinates=2 * width))
    return rows


def off_domain_controls():
    cases = (
        ((-1, 2), (1, -1)),
        ((Fraction(1, 2), Fraction(-1, 3)), (Fraction(2, 3), Fraction(1, 5))),
        ((-1, 0, 1), (1, 0, -1)),
    )
    checks, maximum_result_bits = 0, 0
    for data, scratch in cases:
        for tail in (False, True):
            for first_inverse in (False, True):
                first = polynomial_lift(data, scratch, inverse=first_inverse, tail=tail)
                second = polynomial_lift(*first, inverse=not first_inverse, tail=tail)
                assert second == (data, scratch)
                maximum_result_bits = max(maximum_result_bits,
                    max(max(abs(a.numerator).bit_length(), a.denominator.bit_length())
                        for register in first for a in register))
                checks += 1
    return dict(two_sided_inverse_checks=checks, maximum_returned_rational_bits=maximum_result_bits)


def jacobian_controls(max_width=8):
    rows = []
    inactive = ((Fraction(1), Fraction(1)), (Fraction(0), Fraction(-1)))
    for width in range(2, max_width + 1):
        block = active_jacobian_block(width)
        assert block['trace'] != 0 and block['determinant'] == -1
        for tail in (False, True):
            columns = []
            for direction in range(2 * width):
                point = [Dual(0, int(i == direction)) for i in range(2 * width)]
                output = _lift(point[:width], point[width:], tail=tail)
                flat = output[0] + output[1]
                assert all(a.value == 0 for a in flat)
                columns.append(tuple(a.tangent for a in flat))
            active = 0
            for i in range(width):
                positions = (i, width + i)
                actual = tuple(tuple(columns[col][row] for col in positions) for row in positions)
                is_active = int(tail) <= i < width - 1
                assert actual == (block['block'] if is_active else inactive)
                active += int(is_active)
                for j in range(i + 1, width):
                    assert all(columns[col][row] == 0 for row in positions for col in (j, width + j))
            rows.append(dict(width=width, tail=tail, active_blocks=active,
                             active_trace=str(block['trace']), active_determinant=-1,
                             differentiated_directions=2 * width,
                             infinite_order_certified=active > 0))
    return rows


def audit():
    arithmetic, gates = arithmetic_controls(), gate_controls()
    encoded, off_domain, derivatives = encoded_controls(), off_domain_controls(), jacobian_controls()
    bounds = [shared_polynomial_bound(n) for n in (5, 6, 7, 8, 11, 16, 25, 50, 69, 100, 128)]
    here = Path(__file__).resolve().parent
    sources = ('polynomial_group_model.py', 'polynomial_group_audit.py', 'test_polynomial_group.py',
               'finite-polynomial-group-obstruction.md', 'sweep_tail_group.py',
               'sweep-tail-group.md', 'gate_group.py', 'snaperz.py', 'arithmetic_return_family.py')
    return dict(
        scope='Exponential explicit dimension for finite rational polynomial A/P groups; compact infinite-order polynomial lifts exist.',
        external_input=dict(author='Marc Abboud', theorem='Theorem A, odd primes only; here p=3',
                            source='https://arxiv.org/pdf/2201.11004',
                            usage='Finite polynomial 3-groups obey the rational Minkowski bound.'),
        arithmetic_controls=arithmetic, gate_controls=gates, finite_group_bounds=bounds,
        encoded_controls=encoded, off_domain_controls=off_domain, derivative_controls=derivatives,
        totals=dict(catalan_states=sum(row['catalan_states'] for row in encoded),
                    encoded_update_checks=sum(row['encoded_update_checks'] for row in encoded),
                    differentiated_directions=sum(row['differentiated_directions'] for row in derivatives),
                    complete_canonical_period_traversals=0),
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources},
        limitations=[
            'The finite-group theorem supports arbitrary words in both A and P on all Catalan states.',
            'Finite encoded trajectories do not imply a finite ambient polynomial group.',
            'The explicit 2n-coordinate lift provides one-step simulation, not fast powering or counting.',
            'The audit does not prove an exponential canonical period or an unrestricted algorithmic lower bound.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')

"""Degree certificates against global powering of polynomial shear lifts.

The finite encoded dynamics can still have short periods. These bounds
concern arithmetic circuits for the actual ambient polynomial iterates.
"""

from fractions import Fraction
from math import factorial

from algebraic_membership import Poly


class PowerAuditLimit(Exception):
    """A symbolic validation cap; never a conclusion about counting."""


def degree(poly):
    return max((sum(powers) for powers in poly.terms), default=-1)


def univariate(coefficients):
    return Poly(1, {(i,): Fraction(value) for i, value in enumerate(coefficients) if value})


def compose(poly, argument):
    if poly.variables != 1:
        raise ValueError('the substituted polynomial must be univariate')
    result = argument.coerce(0)
    for exponent in range(degree(poly), -1, -1):
        result = result * argument + poly.terms.get((exponent,), 0)
    return result


def pair_polynomials(width, mass=3):
    """Exact restriction of the implemented gates to a fixed pair mass."""
    if type(width) is not int or width < 2:
        raise ValueError('width at least two is required')
    if type(mass) is not int and not isinstance(mass, Fraction):
        raise ValueError('an exact rational mass is required')
    x = Poly.variable(1, 0)
    zero_x, zero_other, one_x = x.coerce(1), x.coerce(1), x
    for j in range(1, width + 1):
        zero_x *= j - x
        zero_other *= j - (mass - x)
    for j in range(2, width + 1):
        one_x *= j - x
    zero_x *= Fraction(1, factorial(width))
    zero_other *= Fraction(1, factorial(width))
    one_x *= Fraction(1, factorial(width - 1))
    forward = x - 1 + zero_x + (mass - x + 1) * one_x
    backward = x + (1 - zero_x) * (1 - x * zero_other)
    return forward, backward


def lift_polynomials(forward, backward, first, second):
    output_first = second + compose(forward, first)
    return output_first, first - compose(backward, output_first)


def scalar_certificate(forward, backward, points, permutation):
    """Validate one rational finite permutation and the general degree lemma.

    The supplied finite table is explicitly charged data, not a way to
    discover a canonical orbit. Involutions are returned as outside scope.
    """
    points = tuple(Fraction(x) for x in points)
    permutation = tuple(permutation)
    count = len(points)
    if count < 2 or len(set(points)) != count or sorted(permutation) != list(range(count)):
        raise ValueError('distinct rational points and a matching permutation are required')
    inverse = [None] * count
    for i, j in enumerate(permutation):
        inverse[j] = i
    for i, point in enumerate(points):
        if (forward.evaluate((point,)) != points[permutation[i]] or
                backward.evaluate((point,)) != points[inverse[i]]):
            raise ValueError('polynomials do not interpolate the permutation and its inverse')
    involution = all(permutation[permutation[i]] == i for i in range(count))
    mean = sum(points) / count
    skew = sum((point - mean) * (points[permutation[i]] - points[inverse[i]])
               for i, point in enumerate(points))
    assert skew == 0
    df, dg, dh = degree(forward), degree(backward), degree(forward - backward)
    if not involution:
        assert min(df, dg, dh) >= 2
    return dict(point_count=count, involution=involution,
                noninvolution_obstruction_certified=not involution,
                forward_degree=df, backward_degree=dg, difference_degree=dh,
                centered_skew_sum=str(skew))


def symbolic_line_trace(forward, backward, steps, mass=3, max_degree=512):
    """Expand only bounded audit iterates on (x,0), with exact coefficients.

    The cap uses an upper degree estimate before each composition. Hitting
    it is inconclusive for the symbolic audit, not a measured lower bound.
    """
    if type(steps) is not int or steps < 0 or type(max_degree) is not int or max_degree < 1:
        raise ValueError('nonnegative steps and a positive degree cap are required')
    first, second = Poly.variable(1, 0), Poly(1, {})
    total, rows = first.coerce(0), []
    for step in range(1, steps + 1):
        first_upper = max(degree(second), degree(forward) * degree(first))
        second_upper = max(degree(first), degree(backward) * first_upper)
        if max(first_upper, second_upper) > max_degree:
            raise PowerAuditLimit('symbolic degree cap; no endpoint or counting conclusion')
        total += mass - first
        first, second = lift_polynomials(forward, backward, first, second)
        rows.append(dict(step=step, first_degree=degree(first), second_degree=degree(second),
                         cumulative_terminal_degree=degree(total),
                         expanded_terms=len(first.terms) + len(second.terms) + len(total.terms)))
    return rows, (first, second), total


def ambient_power_bound(width, steps):
    """Cheap certified bounds, keeping exponentially large degrees factored.

    steps is an arbitrary supplied horizon, never an asserted p_n. The
    gate bound is integral and slightly weaker than the exact logarithm.
    """
    if type(width) is not int or width < 2 or type(steps) is not int or steps < 1:
        raise ValueError('width >=2 and a positive integer horizon are required')
    base = 2 * width + 1
    per_step = base.bit_length() - 1
    initial = width.bit_length()  # ceil(log2(width+1))
    return dict(
        width=width, horizon=steps,
        degree_lower_bound=dict(factor=width + 1, base=base, exponent=steps),
        full_iterate_gates_at_least=initial + steps * per_step,
        terminal_at_horizon_gates_at_least=initial + (steps - 1) * per_step,
        cumulative_terminal_gates_at_least=0 if steps == 1 else initial + (steps - 2) * per_step,
        changed_coordinates='Charge the forward and inverse coordinate circuits in addition to the query circuit.',
        canonical_period_computed=False,
        scope='Exact ambient rational functions, not agreement only on the finite Catalan encoding.')

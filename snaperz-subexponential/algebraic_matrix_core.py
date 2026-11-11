"""Matrix-degree obstruction for shared regular algebraic A/P models.

No period is computed. The finite numeric certificate reuses the existing
alternating-containment certificate; its failure is inconclusive.
The remaining routines implement small exact representation controls.
"""

from fractions import Fraction
from math import comb

from common_reversal import inverse_permutation
from sweep_tail_group import prime_support_certificate


def jordan_excludes(degree, matrix_degree):
    """Compare degree!/2 > (max(matrix_degree,72)+1)! without factorials."""
    if type(degree) is not int or degree < 5 or type(matrix_degree) is not int or matrix_degree < 1:
        raise ValueError("permutation degree >=5 and positive matrix degree required")
    return degree > max(matrix_degree, 72)+1


def alternating_core_bound(degree):
    if type(degree) is not int or degree < 5:
        raise ValueError("permutation degree at least five required")
    certified = degree >= 74
    return dict(permutation_degree=degree,
                matrix_degree_at_least=degree-1 if certified else None,
                status="certified" if certified else "outside_selected_large_degree_bound",
                jordan_padding_degree=72,
                factorials_materialized=False,
                canonical_period_computed=False)


def shared_matrix_core_bound(width):
    group = prime_support_certificate(width)
    if not group["alternating_containment_certified"]:
        return dict(width=width, catalan_states=group["catalan_states"],
                    alternating_containment_certified=False,
                    status="sufficient_group_test_inconclusive",
                    matrix_degree_at_least=None, canonical_period_computed=False)
    result = alternating_core_bound(group["catalan_states"])
    return dict(width=width, catalan_states=group["catalan_states"],
                alternating_containment_certified=True, **result)


def simplex_point(label, size):
    if type(size) is not int or size < 2 or type(label) is not int or not 0 <= label < size:
        raise ValueError("valid simplex label and size >=2 required")
    return ((-1,) * (size-1) if label == size-1
            else tuple(int(i == label) for i in range(size-1)))


def simplex_apply(permutation, vector, scalar=1):
    """Apply the degree-(N-1) standard matrix from a supplied N-point table.

    This avoids a dense audit matrix, not the exponentially sized base
    degree in a large Snaperz instance. The whole permutation is input.
    """
    permutation, vector = tuple(permutation), tuple(vector)
    inverse_permutation(permutation)
    if len(vector) != len(permutation)-1 or not vector:
        raise ValueError("vector has the wrong simplex dimension")
    coefficients = [0] * len(permutation)
    for i, value in enumerate(vector):
        coefficients[permutation[i]] = value
    return tuple(scalar*(value-coefficients[-1]) for value in coefficients[:-1])


def projective_normalize(vector):
    vector = tuple(Fraction(a) for a in vector)
    first = next((a for a in vector if a), None)
    if first is None:
        raise ValueError("a projective point cannot be zero")
    return tuple(a/first for a in vector)


def matmul(left, right):
    if not left or not right or any(len(row) != len(right) for row in left):
        raise ValueError("compatible nonempty matrices required")
    width = len(right[0])
    if any(len(row) != width for row in right):
        raise ValueError("rectangular matrices required")
    return tuple(tuple(sum(left[i][k]*right[k][j] for k in range(len(right)))
                       for j in range(width)) for i in range(len(left)))


def matvec(matrix, vector):
    if any(len(row) != len(vector) for row in matrix):
        raise ValueError("compatible matrix and vector required")
    return tuple(sum(a*b for a, b in zip(row, vector)) for row in matrix)


class ExpansionLimit(Exception):
    """An explicit audit expansion was refused; no counting conclusion."""


def symmetric_power(matrix, degree, max_degree=32):
    """Exact Sym^degree matrix on (x^degree,x^(degree-1)y,...,y^degree)."""
    if type(degree) is not int or degree < 0 or type(max_degree) is not int or max_degree < 0:
        raise ValueError("nonnegative integer degree and cap required")
    if degree > max_degree:
        raise ExpansionLimit("explicit symmetric-power audit cap exceeded")
    if len(matrix) != 2 or any(len(row) != 2 for row in matrix):
        raise ValueError("two-by-two matrix required")
    (a, b), (c, d) = matrix
    rows = []
    for j in range(degree+1):
        row = [0] * (degree+1)
        for r in range(degree-j+1):
            for s in range(j+1):
                row[r+s] += (comb(degree-j, r)*a**(degree-j-r)*b**r
                             *comb(j, s)*c**(j-s)*d**s)
        rows.append(tuple(row))
    return tuple(rows)


def veronese(point, degree):
    if type(degree) is not int or not 0 <= degree <= 32 or len(point) != 2:
        raise ValueError("two coordinates and an explicit audit degree 0..32 required")
    x, y = point
    return tuple(x**(degree-j)*y**j for j in range(degree+1))


def implicit_three_point_control(degree):
    if type(degree) is not int or degree < 1 or degree % 2 == 0:
        raise ValueError("positive odd degree required for this control")
    return dict(matrix_degree=2, symmetric_feature_dimension=degree+1,
                tensor_feature_dimension=dict(base=2, exponent=degree),
                encoded_points=3, group="S_3",
                veronese_images="first basis vector; last basis vector; all coordinates -1",
                feature_coordinates_materialized=0,
                supplied_feature_degree=degree, canonical_period_computed=False)

"""Exact lower bounds for linear models of a supplied periodic orbit.

These routines do not discover a period. Factoring and modular rank work
are diagnostic costs, not a fast Snaperz counting algorithm.
"""

from math import comb, gcd


def factor_integer(value):
    """Deterministic trial division; no probable-prime claims are used."""
    if type(value) is not int or value < 1:
        raise ValueError("a positive integer is required")
    factors = {}
    divisor = 2
    while divisor * divisor <= value:
        while value % divisor == 0:
            factors[divisor] = factors.get(divisor, 0) + 1
            value //= divisor
        divisor = 3 if divisor == 2 else divisor + 2
    if value > 1:
        factors[value] = factors.get(value, 0) + 1
    return factors


def totient(value):
    result = value
    for prime in factor_integer(value):
        result = result // prime * (prime - 1)
    return result


def faithful_cyclotomic_degree(period):
    """Minimum sum phi(d) over orders d>1 whose lcm is period.

    A lone factor 2 can share an odd-order cyclotomic block at no extra
    degree. A positive-mean rational scalar observable additionally needs
    the constant mode, so its linear dimension is at least this value + 1.
    """
    factors = factor_integer(period)
    return sum(prime**(power - 1) * (prime - 1)
               for prime, power in factors.items()
               if prime != 2 or power > 1 or len(factors) == 1)


def multiplicative_order_certificate(base, modulus):
    if modulus < 2 or gcd(base, modulus) != 1:
        raise ValueError("a unit modulo an integer greater than one is required")
    order = totient(modulus)
    for prime in factor_integer(order):
        while order % prime == 0 and pow(base, order // prime, modulus) == 1:
            order //= prime
    checks = {prime: pow(base, order // prime, modulus)
              for prime in factor_integer(order)}
    assert pow(base, order, modulus) == 1 and all(v != 1 for v in checks.values())
    return {"base": base, "modulus": modulus, "order": order,
            "order_factorization": factor_integer(order),
            "power_at_order": 1, "proper_prime_divisor_powers": checks}


def binary_linear_bound(period):
    """Necessary dimension for a faithful homogeneous F_2 linear orbit.

    The maximum of prime-power bounds is valid, but need not be the exact
    minimum when several prime powers occur. Any nonlinear decoder is
    allowed if it recovers the actual orbit state.
    """
    factors = factor_integer(period)
    certificates = [multiplicative_order_certificate(2, prime**power)
                    for prime, power in factors.items() if prime != 2]
    two_power = factors.get(2, 0)
    unipotent = 2**(two_power - 1) + 1 if two_power else 0
    return {"dimension_lower_bound": max([unipotent] + [c["order"] for c in certificates]),
            "unipotent_lower_bound": unipotent, "odd_order_certificates": certificates}


def polynomial_marker_capacity(dimension, degree):
    """Dimension of all polynomials of total degree at most degree."""
    if any(type(v) is not int or v < 0 for v in (dimension, degree)):
        raise ValueError("nonnegative integer dimension and degree required")
    return comb(dimension + degree, degree)


def minimum_polynomial_marker_dimension(period, degree):
    if type(period) is not int or period < 1 or type(degree) is not int or degree < 1:
        raise ValueError("positive integer period and degree required")
    low, high = 0, period - 1
    while low < high:
        middle = (low + high) // 2
        if polynomial_marker_capacity(middle, degree) >= period:
            high = middle
        else:
            low = middle + 1
    return low


def period_bounds(period):
    return {"period": period, "factorization": factor_integer(period),
            "linear_root_marker_dimension": period,
            "linear_positive_mean_observable_dimension": 1 + faithful_cyclotomic_degree(period),
            "polynomial_marker_minimum_variables": {
                degree: minimum_polynomial_marker_dimension(period, degree)
                for degree in (1, 2, 3, 4)},
            "binary_linear": binary_linear_bound(period)}


def _trim(polynomial):
    while polynomial and polynomial[-1] == 0:
        polynomial.pop()
    return polynomial


def _remainder(first, second, modulus):
    result = first[:]
    inverse = pow(second[-1], -1, modulus)
    while len(result) >= len(second):
        shift = len(result) - len(second)
        coefficient = result[-1] * inverse % modulus
        for index, value in enumerate(second):
            result[index + shift] = (result[index + shift] - coefficient * value) % modulus
        _trim(result)
    return result


def cyclic_rank_mod_prime(sequence, modulus=1000003):
    """Exact cyclic Hankel rank over F_modulus, a lower bound over Q/R.

    Rank = length - degree gcd(sum h[t] X^t, X^length - 1).
    The supplied sequence is treated as periodic; no primality of its
    length or primitive-period assertion is needed. No floating point.
    """
    sequence = tuple(sequence)
    if not sequence or any(type(x) is not int for x in sequence):
        raise ValueError("a nonempty integer sequence is required")
    if modulus < 2 or factor_integer(modulus) != {modulus: 1}:
        raise ValueError("the coefficient modulus must be prime")
    first = [modulus - 1] + [0] * (len(sequence) - 1) + [1]
    second = _trim([value % modulus for value in sequence])
    while second:
        first, second = second, _remainder(first, second, modulus)
    inverse = pow(first[-1], -1, modulus)
    monic = [value * inverse % modulus for value in first]
    return {"modulus": modulus, "length": len(sequence),
            "rank": len(sequence) - len(monic) + 1,
            "gcd_coefficients": monic}


def cyclic_rank_over_rationals(sequence):
    """Exact rational cyclic rank via nonnegative primitive-root energies.

    For each d dividing p, sum the sequence in residue classes modulo d.
    Orthogonality gives S_d=d*sum_r residues[r]^2. Subtract energies at
    proper divisor orders to obtain the primitive d-root energy E_d.
    Rationality makes every primitive mode present iff E_d is positive.
    This reads the supplied complete sequence O(tau(p)) times; it is not
    an orbit-free rank or counting constructor.
    """
    sequence = tuple(sequence)
    if not sequence or any(type(x) is not int for x in sequence):
        raise ValueError("a nonempty integer sequence is required")
    period = len(sequence)
    divisors = [1]
    for prime, power in factor_integer(period).items():
        divisors = [divisor * prime**exponent
                    for divisor in divisors for exponent in range(power + 1)]
    divisors.sort()
    energies = {}
    rank = 0
    records = []
    for divisor in divisors:
        residues = [0] * divisor
        for index, value in enumerate(sequence):
            residues[index % divisor] += value
        all_energy = divisor * sum(value * value for value in residues)
        primitive_energy = all_energy - sum(energy for order, energy in energies.items()
                                           if divisor % order == 0)
        assert primitive_energy >= 0
        energies[divisor] = primitive_energy
        dimension = totient(divisor) if primitive_energy else 0
        rank += dimension
        records.append({"order": divisor, "all_root_energy": all_energy,
                        "primitive_energy": primitive_energy, "dimension": dimension})
    return {"length": period, "rank": rank, "orders": records,
            "input_terms_scanned": period * len(divisors),
            "allocated_residue_entries": sum(divisors),
            "largest_residue_array": period}

"""Exact controls for the terminal correlation natural-boundary theorem.

Cycle spectra are computed from supplied explicit words. The window
compiler and literal root ramps retain their construction work. Nothing
here discovers a long canonical period without traversing it.
"""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, lcm

from scalar_counter import _advance
from terminal_boltzmann import compile_polynomials, natural


def divisors(n):
    if type(n) is not int or n < 1:
        raise ValueError('positive integer required')
    small = [d for d in range(1, isqrt(n) + 1) if n % d == 0]
    return tuple(small + [n // d for d in reversed(small) if d * d != n])


def mobius(n):
    sign, p = 1, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            sign = -sign
            if n % p == 0:
                return 0
        p += 1
    return -sign if n > 1 else sign


def ramanujan(order, time):
    """Sum of the time-th powers of primitive order-th roots, exactly."""
    return sum(d * mobius(order // d) for d in divisors(gcd(order, time)))


def _trim(p):
    while p and not p[-1]:
        p.pop()
    return tuple(p)


def _divide_monic(first, second, work):
    remainder = list(first)
    quotient = [0] * max(0, len(first) - len(second) + 1)
    assert second and second[-1] == 1
    for offset in range(len(quotient) - 1, -1, -1):
        coefficient = remainder[offset + len(second) - 1]
        quotient[offset] = coefficient
        if coefficient:
            for j, a in enumerate(second):
                remainder[offset + j] -= coefficient * a
                work['polynomial_coefficient_updates'] += 1
    return _trim(quotient), _trim(remainder)


def cyclotomic_factors(period, work):
    factors = {}
    for d in divisors(period):
        polynomial = (-1,) + (0,) * (d - 1) + (1,)
        work['polynomial_initialized_cells'] += d + 1
        for e in divisors(d)[:-1]:
            polynomial, remainder = _divide_monic(polynomial, factors[e], work)
            assert not remainder
        factors[d] = polynomial
    return factors


def spectral_profile(word, *, max_period=10000, max_pairs=2000000, work=None):
    """Exact Fourier support orders and total mass at each order.

    For a period-p binary word the per-frequency weights are |DFT/p|^2.
    Ramanujan sums aggregate them over primitive roots without numerical
    Fourier evaluation. Cyclotomic remainders independently certify zeroes.
    """
    if not word or any(type(bit) is not int or bit not in (0, 1) for bit in word):
        raise ValueError('a nonempty explicit binary integer word is required')
    if any(type(cap) is not int or cap < 1 for cap in (max_period, max_pairs)):
        raise ValueError('positive integer caps required')
    period, visits = len(word), sum(word)
    if period > max_period or visits * visits > max_pairs:
        raise ValueError('explicit spectral construction cap exceeded')
    if work is None:
        work = Counter()
    work['word_bits'] += period
    positions = [i for i, bit in enumerate(word) if bit]
    counts = [0] * period
    for i in positions:
        for j in positions:
            counts[(j - i) % period] += 1
            work['autocorrelation_pairs'] += 1
    factors, masses = cyclotomic_factors(period, work), {}
    for order, polynomial in factors.items():
        ds = divisors(order)
        coefficients = [(d, d * mobius(order // d)) for d in ds]
        numerator = 0
        for t, count in enumerate(counts):
            if count:
                numerator += count * sum(a for d, a in coefficients if t % d == 0)
                work['ramanujan_divisibility_checks'] += len(coefficients)
        mass = Fraction(numerator, period * period)
        _, remainder = _divide_monic(word, polynomial, work)
        assert mass >= 0 and bool(mass) == bool(remainder)
        if mass:
            masses[order] = mass
    assert sum(masses.values()) == Fraction(visits, period)
    assert masses.get(1, 0) == Fraction(visits * visits, period * period)
    return dict(period=period, visits=visits, correlation_counts=tuple(counts),
                order_masses=masses, terminal_period=lcm(*masses),
                spectral_rank=sum(len(factors[d]) - 1 for d in masses))


def correlation_polynomials(max_lag, *, max_frontiers=200000, max_gates=2000000):
    """Exact c_t(z)=Pr_z(B_0=B_t=1), using the charged full cone compiler."""
    natural(max_lag, 'maximum lag')
    table = compile_polynomials(max_lag + 1, max_frontiers=max_frontiers, max_gates=max_gates)
    polynomials = [[0] * (max_lag + 2) for _ in range(max_lag + 1)]
    work = Counter(table.work)
    for word, polynomial in table.polynomials.items():
        if word[0] != '1':
            continue
        for t, bit in enumerate(word):
            if bit == '1':
                for j, coefficient in enumerate(polynomial):
                    polynomials[t][j] += coefficient
                    work['correlation_coefficient_updates'] += 1
    result = tuple(_trim(p) for p in polynomials)
    assert all(len(p) <= t + 2 for t, p in enumerate(result))
    return result, dict(work)


def root_ramp_certificate(width, work=None):
    """Construct a nonsingular observation minor with no period query.

    H_ij=b_(i+j), 0<=i,j<width, is antitriangular with diagonal one.
    Reversing its columns gives a unit lower triangular Toeplitz matrix.
    The returned inverse coefficients bound its inverse norm.
    """
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')
    if work is None:
        work = Counter()
    x, bits = [width] + [0] * (width - 1), []
    for t in range(2 * width - 1):
        bits.append(x[-1])
        if t < 2 * width - 2:
            _advance(x)
            work['ramp_sweeps'] += 1
            work['ramp_gates'] += width - 1
    assert bits[:width] == [0] * (width - 1) + [1]
    lower = bits[width - 1:]
    inverse = [1]
    for k in range(1, width):
        inverse.append(-sum(lower[j] * inverse[k - j] for j in range(1, k + 1)))
        work['inverse_coefficient_products'] += k
    assert sum(map(abs, inverse)) <= 2 ** (width - 1)
    return dict(width=width, bits=tuple(bits), inverse_coefficients=tuple(inverse),
                determinant=(-1) ** (width * (width - 1) // 2))


def gram_floor(width, r):
    """Lower bound for the smallest width-by-width correlation Gram eigenvalue.

    Parameterize z=r(1-r), C(z)=1/(1-r), using exact rational r.
    """
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')
    if type(r) not in (int, Fraction) or not 0 < r <= Fraction(1, 2):
        raise ValueError('exact rational r in (0,1/2] required')
    r = Fraction(r)
    return (1 - r) * (r * (1 - r)) ** width / 4 ** (width - 1)

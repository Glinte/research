"""Identity submatrices for exact root returns indexed by time digits.

The constructor is polynomial in the bit length of a supplied period.
It constructs one row/column witness, not an automaton or the full matrix.
Canonical period discovery is a separate, unsolved problem.
"""

from math import gcd, isqrt


def _positive(value, name, minimum=1):
    if type(value) is not int or value < minimum:
        raise ValueError(f'{name} must be an integer >= {minimum}')


def digits(value, base=2, length=None):
    _positive(base, 'base', 2)
    _positive(value, 'value', 0)
    result = []
    while value:
        value, digit = divmod(value, base)
        result.append(digit)
    if length is None:
        length = max(1, len(result))
    _positive(length, 'length', 0)
    if len(result) > length:
        raise ValueError('value does not fit the requested digit length')
    result.extend([0] * (length - len(result)))
    return tuple(reversed(result))


def from_digits(word, base=2):
    _positive(base, 'base', 2)
    value = 0
    for digit in word:
        if type(digit) is not int or not 0 <= digit < base:
            raise ValueError('digit outside the base alphabet')
        value = base * value + digit
    return value


def parameters(period, base=2):
    _positive(period, 'period')
    _positive(base, 'base', 2)
    coprime = period
    while (factor := gcd(coprime, base)) > 1:
        coprime //= factor
    smooth = period // coprime
    prefix_power, prefix_digits = 1, 1
    while prefix_power < coprime:
        prefix_power *= base
        prefix_digits += 1
    suffix_power, suffix_digits = 1, 0
    while suffix_power < period or suffix_power % smooth:
        suffix_power *= base
        suffix_digits += 1
    return {'period': period, 'base': base, 'smooth_part': smooth,
            'coprime_part': coprime, 'prefix_power': prefix_power,
            'prefix_digits': prefix_digits, 'suffix_power': suffix_power,
            'suffix_digits': suffix_digits,
            'maximum_cross_query': (prefix_power + coprime - 1) * suffix_power + period - smooth}


def witness(period, index, base=2):
    p = parameters(period, base)
    if type(index) is not int or not 0 <= index < p['coprime_part']:
        raise ValueError('index outside the proved identity submatrix')
    prefix = p['prefix_power'] + index
    suffix = p['smooth_part'] * (-(p['suffix_power'] // p['smooth_part']) * prefix
                                 % p['coprime_part'])
    return {'index': index, 'prefix': prefix, 'suffix': suffix,
            'prefix_digits': digits(prefix, base, p['prefix_digits']),
            'suffix_digits': digits(suffix, base, p['suffix_digits'])}


def cross_query(period, row, column, base=2):
    p = parameters(period, base)
    left, right = witness(period, row, base), witness(period, column, base)
    return left['prefix'] * p['suffix_power'] + right['suffix']


def is_prime_trial(value):
    """Exact small-instance checker; not used by the witness constructor."""
    if type(value) is not int or value < 2:
        return False
    if value % 2 == 0:
        return value == 2
    return all(value % divisor for divisor in range(3, isqrt(value) + 1, 2))


def power_two_return(word, exponent):
    """Positive control: exponent+1 states recognize divisibility by 2^exponent.

    Reads binary digits most significant first. Starting in the accepting
    state handles zero and arbitrary leading zeros correctly.
    """
    _positive(exponent, 'exponent', 0)
    trailing = exponent
    for bit in word:
        if type(bit) is not int or bit not in (0, 1):
            raise ValueError('binary word required')
        trailing = min(exponent, trailing + 1) if bit == 0 else 0
    return trailing == exponent

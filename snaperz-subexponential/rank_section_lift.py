"""Exact block period of a delayed binary section word driven by repeated counts."""

from math import lcm


def _rotation_length(word):
    return next(
        k
        for k in range(1, len(word) + 1)
        if len(word) % k == 0 and word[k:] + word[:k] == word
    )


def rotations(h, jump, initial, lengths):
    """For s=1+sum(lengths), return the first sections and their period in blocks."""
    if h not in (3, 4) or jump not in (1, 2):
        raise ValueError("need h=3,4 and jump=1,2")
    if not lengths or len(initial) != sum(lengths) + 1:
        raise ValueError("the boundary must be at distance s-1")
    if set(initial) - {0, 1} or initial[-1] != 1:
        raise ValueError("invalid marker at the next boundary")
    words = []
    pos = 0
    for m in lengths:
        if m < 2 or not initial[pos]:
            raise ValueError("missing first marker")
        inner = tuple(h + jump * x for x in initial[pos + 1 : pos + m])
        first = 438 - sum(inner)
        if first not in (h, h + jump):
            raise ValueError("inconsistent weight")
        words.append((first, *inner))
        pos += m
    return words, lcm(*map(_rotation_length, words))


def _primes(bound):
    sieve = bytearray([1]) * (bound + 1)
    for i in range(2, bound + 1):
        if sieve[i]:
            yield i
            for j in range(i * i, bound + 1, i):
                sieve[j] = 0


def _orbit_order(matrix, start, prime):
    """Given a certified periodic orbit mod prime, find its order by divisor tests."""
    d = len(start)
    # The rational lift gives the universal multiple lcm(1,...,2d+2).
    bound = 2 * d + 2
    factors = tuple(_primes(bound))
    multiple = lcm(*range(1, bound + 1))
    # Restrict to the orbit span by finding the first monic relation by elimination.
    pivots = {}
    vector = list(start)
    for k in range(d + 1):
        row = vector + [0] * k + [1]
        for j in range(d):
            if not row[j]:
                continue
            if j not in pivots:
                inv = pow(row[j], -1, prime)
                pivots[j] = [(x * inv) % prime for x in row]
                break
            factor = row[j]
            for i, x in enumerate(pivots[j]):
                row[i] = (row[i] - x * factor) % prime
        else:
            assert k and row[-1] == 1
            coeff = [(-x) % prime for x in row[d:-1]]
            break
        vector = [
            sum(x * a for x, a in zip(vector, r, strict=True)) % prime for r in matrix
        ]
        if vector == list(start):
            return k + 1
    else:
        raise ArithmeticError("missing linear dependence")
    assert len(coeff) == k

    def product(a, b):
        result = [0] * (2 * k - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    result[i + j] += x * y
        for i in range(2 * k - 2, k - 1, -1):
            factor = result[i] % prime
            if factor:
                for j, x in enumerate(coeff):
                    result[i - k + j] += factor * x
        return [x % prime for x in result[:k]]

    one = [1] + [0] * (k - 1)
    powers = [[0, 1] + [0] * (k - 2) if k > 1 else coeff]
    while len(powers) < multiple.bit_length():
        powers.append(product(powers[-1], powers[-1]))

    def returns(exponent):
        value = one
        while exponent:
            i = (exponent & -exponent).bit_length() - 1
            value = product(value, powers[i])
            exponent &= exponent - 1
        return value == one

    if not returns(multiple):
        raise ValueError("orbit violates the periodicity certificate")
    for p in factors:
        while multiple % p == 0 and returns(multiple // p):
            multiple //= p
    return multiple


def block_period(h, jump, initial, rules):
    """Least shift in whole blocks, or ValueError if the drive cannot continue.

    rules encodes one block of section lengths by the EndpointWord convention.
    The initial queue is the first s Z bits, including the first section start.
    """
    from rank_section_linear import MOD, EndpointWord

    initial = tuple(initial)
    rules = list(rules)
    if not rules or len(initial) < 2:
        raise ValueError("need a nonempty length block and delay at least two")
    root = len(rules) - 1
    d = len(initial) + 1
    # Certify at least dim Sym^2 blocks by doubling the compressed expression.
    for _ in range((d * (d + 1) // 2 - 1).bit_length()):
        j = len(rules) - 1
        rules.append((j, j))
    certificate = EndpointWord(h, jump, initial, rules)
    return _orbit_order(certificate.maps[root], (*initial, 1), MOD)

"""Finite permutation groups of externally driven synchronous dividers.

A tree (s, children) adds s at the root and applies the section indexed
by the original first digit. The empty tuple represents a depth-zero tree.
Functions use y = q-1-z, and compose(g, h) applies h first.
"""

from functools import cache


def _check(n, q):
    if type(n) is not int or n < 0 or type(q) is not int or q < 2:
        raise ValueError("use nonnegative depth and radix at least two")


@cache
def identity(n, q=4):
    _check(n, q)
    return (0, (identity(n-1, q),)*q) if n else ()


@cache
def step(n, bit=1, q=4):
    """Add bit to the first digit. Later digits see the old previous digit."""
    _check(n, q)
    if bit not in (0, 1):
        raise ValueError("input must be a bit")
    if n == 0:
        return ()
    return bit, (step(n-1, 1, q),)+(step(n-1, 0, q),)*(q-1)


def apply(g, y):
    out = []
    for a in y:
        s, sections = g
        out.append((a+s) % len(sections))
        g = sections[a]
    return tuple(out)


def compose(g, h):
    if not g:
        return ()
    a, left = g
    b, right = h
    q = len(left)
    return (a+b) % q, tuple(compose(left[(i+b) % q], x) for i, x in enumerate(right))


def inverse(g):
    if not g:
        return ()
    s, sections = g
    q = len(sections)
    return -s % q, tuple(inverse(sections[i-s]) for i in range(q))


def power(g, k):
    if not g or k == 1:
        return g
    if k < 0:
        return power(inverse(g), -k)
    if not k:
        return 0, tuple(power(x, 0) for x in g[1])
    half = power(g, k//2)
    result = compose(half, half)
    return compose(g, result) if k % 2 else result


def drive(n, bits, q=4):
    """Chronological ordinary-time word, with the idle action divided out."""
    result = identity(n, q)
    back = inverse(step(n, 0, q))
    for bit in bits:
        result = compose(step(n, bit, q), compose(result, back))
    return result


def moments(g):
    """Return all abelian coordinates of a member of H, else None."""
    if not g:
        return ()
    s, sections = g
    q = len(sections)
    child = [moments(x) for x in sections]
    if None in child:
        return None
    out = [s]
    for v in zip(*child):
        if sum(v) % q:
            return None
        out.append(-sum(i*a for i, a in enumerate(v)) % q)
    return tuple(out)


def pulse_moments(n, bits, q=4):
    """Same abelian coordinates from the input only, in O(n) space."""
    _check(n, q)
    m = [0]*n
    for bit in bits:
        if bit not in (0, 1):
            raise ValueError("input must be a bit")
        for i in range(n-1, 0, -1):
            m[i] = (m[i]+m[i-1]) % q
        if n:
            m[0] = (m[0]+bit) % q
    return tuple(m)


def dimension(n, q=4):
    """Logarithm to base q of the number of normalized drive actions."""
    _check(n, q)
    if q == 2:
        return n
    return ((q**n-1)*(q-2)+n*(q-1))//(q-1)**2


def time_modulus(n, q=4):
    """Order of the idle letter modulo H."""
    _check(n, q)
    if n < 2:
        return 1
    d, i = q, 2
    result = q
    while i*i <= d:
        if d % i == 0:
            while d % i == 0:
                d //= i
            k = i
            while k < n:
                result *= i
                k *= i
        i += 1
    if d > 1:
        k = d
        while k < n:
            result *= d
            k *= d
    return result


def _fill(m, digits, q):
    if not m:
        return ()
    n = len(m)-1
    first = [tuple(next(digits) for _ in range(n)) for _ in range(q-2)]
    last = []
    for j in range(n):
        b = -sum(x[j] for x in first)
        c = -m[j+1]-sum(i*x[j] for i, x in enumerate(first))
        last.append((c-(q-2)*b) % q)
    penultimate = tuple((-a-sum(x[j] for x in first)) % q for j, a in enumerate(last))
    child = first+[penultimate, tuple(last)]
    return m[0], tuple(_fill(v, digits, q) for v in child)


def decode(n, digits, q=4):
    """Bijection from exactly dimension(n, q) q-ary digits to H."""
    _check(n, q)
    digits = tuple(digits)
    if len(digits) != dimension(n, q) or any(
            type(x) is not int or not 0 <= x < q for x in digits):
        raise ValueError("invalid code")
    return _fill(digits[:n], iter(digits[n:]), q)


def _free(g):
    if g:
        for x in g[1][:-2]:
            yield from moments(x)
        for x in g[1]:
            yield from _free(x)


def encode(g):
    """Invert decode on H."""
    m = moments(g)
    if m is None:
        raise ValueError("outside the normalized drive group")
    return m+tuple(_free(g))

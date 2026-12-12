"""Synthesize a normalized divider action by actual binary pulses."""

from functools import cache

from divider_group import compose, identity, inverse, moments, power, step
from divider_order import upper


def _product(gates, e):
    h = e
    for g in gates:
        h = compose(h, g)
    return h


def _bracket(g, h):
    return compose(compose(g, h), inverse(compose(h, g)))


def _depth(g):
    n = 0
    while g:
        n += 1
        g = g[1][0]
    return n


def _commutators(g, n, q):
    """Factor an element with zero moments. At most two pairs for q >= 4."""
    if g == identity(n, q):
        return []
    _, child = g
    e = identity(n-1, q)
    prod = _product(child, e)
    factors = _commutators(prod, n-1, q)
    out = []
    rem = list(child)
    while factors:
        # Send commutators to separate coordinates with two unused coordinates.
        x, y = [e]*q, [e]*q
        prefix = e
        block, factors = factors[:q-2], factors[q-2:]
        for i, (u, v) in enumerate(reversed(block)):
            x[i] = compose(compose(inverse(prefix), u), prefix)
            y[i] = compose(compose(inverse(prefix), v), prefix)
            prefix = compose(prefix, rem[i])
            rem[i] = compose(inverse(_bracket(x[i], y[i])), rem[i])
        x[-2] = inverse(_product(x[:-2], e))
        y[-1] = inverse(_product(y[:-2], e))
        out.append(((0, tuple(x)), (0, tuple(y))))
    t = [e]
    for h in rem[:-1]:
        t.append(compose(t[-1], h))
    if any(h != e for h in t):
        out.append((inverse((0, tuple(t))), (q-1, (e,)*q)))
    return out


def commutators(g):
    """Return pairs with product of x*y*x^-1*y^-1 equal to g."""
    n = _depth(g)
    if moments(g) != (0,)*n:
        raise ValueError("outside the derived subgroup")
    return _commutators(g, n, len(g[1]) if g else 4)


def _reduce(word, q):
    out = []
    for t, a in word:
        if out and out[-1][0] == t:
            a += out.pop()[1]
        if a % q:
            out.append((t, a % q))
    return out


def _lift(word, i, j, q):
    """Apply word at i. Allow unspecified action at j."""
    for t, a in word:
        yield 0, j
        if a <= q-a:
            for _ in range(a):
                yield t, i-j
                yield t+1, j-i
        else:
            for _ in range(q-a):
                yield t+1, i-j
                yield t, j-i
        yield 0, -j


def _reverse(word):
    return [(t, -a) for t, a in reversed(word)]


@cache
def _waste(n, q, t, a):
    """Section at the auxiliary coordinate of a lifted generator power."""
    sigma = 1, (identity(n-1, q),)*q
    h = power(step(n, 1, q), t)
    return compose(compose(h, power(sigma, -a)), inverse(h))


def _compile(g, n, q):
    if not n or g == identity(n, q):
        return []
    s, child = g
    out = [(0, s)]
    if n == 1:
        return _reduce(out, q)
    auxiliary = identity(n-1, q)
    for i, x in enumerate(child[:-1]):
        word = _compile(x, n-1, q)
        out.extend(_lift(word, i, q-1, q))
        for t, a in word:
            auxiliary = compose(auxiliary, _waste(n-1, q, t, a))
    residual = compose(inverse(auxiliary), child[-1])
    for u, v in _commutators(residual, n-1, q):
        a = list(_lift(_compile(u, n-1, q), q-1, 0, q))
        b = list(_lift(_compile(v, n-1, q), q-1, 1, q))
        out.extend(a+b+_reverse(a)+_reverse(b))
    return _reduce(out, q)


def generators(g):
    """Write g as an ordered product of powers of sigma_t."""
    m = moments(g)
    if m is None:
        raise ValueError("outside the normalized drive group")
    if not g:
        return []
    q = len(g[1])
    n = len(m)
    if q == 2:
        # The moment matrix (binom(t, j)) is unit triangular.
        from math import comb
        a = list(m)
        for t in reversed(range(n)):
            for j in range(t):
                a[j] ^= a[t]*(comb(t, j) % 2)
        return [(t, 1) for t in range(n) if a[t]]
    return _compile(g, n, q)


def packet_drive(g, length=None):
    """Produce a radix-four chronological word. All idle runs are multiples of 3.

    The normalized action is g. Length can be specified for common padding
    when congruent to zero modulo three and sufficiently large.
    """
    if g and len(g[1]) != 4:
        raise ValueError("packet realization requires radix four")
    word = generators(g)
    count = sum(a for t, a in word)
    padding = (-count) % 3
    # B has sections A and B. The order of A divides this power of two.
    period = upper(max(0, _depth(g)-1))
    bits = bytearray()
    for t, a in word+[(0, 4*padding)]:
        for _ in range(a):
            k = (t-len(bits)) % period
            k += period*((-k*period) % 3)
            bits.extend(bytes(k))
            bits.append(1)
    if length is not None:
        if type(length) is not int or length < len(bits) or length % 3:
            raise ValueError("insufficient or incompatible drive length")
        bits.extend(bytes(length-len(bits)))
    return bytes(reversed(bits))

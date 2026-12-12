"""Full binary coding for prefixes up to the stopped marker."""

from arithmetic_return_family import inverse_sweep
from snaperz import sweep


def descend(u):
    """One marker step, returning the new prefix and the drop bit."""
    if not u:
        return (), 0
    v = sweep(u)
    if v[-1] == 1:
        return v[:-1], 1
    return v[:-1] + (max(v[-1]-1, 0),), 0


def extend(u, bit):
    """The unique predecessor for a specified drop bit."""
    if bit == 1:
        return inverse_sweep(tuple(u)+(1,))
    if bit != 0:
        raise ValueError("binary symbol required")
    if not u:
        return ()
    return inverse_sweep(tuple(u[:-1])+(u[-1]+(u[-1] > 0),))


def encode(u):
    """Return shortest generation code, or None for a permanent hole."""
    u = tuple(u)
    seen = set()
    bits = []
    while u:
        if u in seen:
            return None
        seen.add(u)
        u, bit = descend(u)
        bits.append(bit)
    return tuple(reversed(bits))


def decode(bits):
    u = ()
    for bit in bits:
        u = extend(u, bit)
    return u


def row(bits, n):
    """Decode at width n when the marker still carries positive mass."""
    u = decode(bits)
    if sum(u) >= n:
        raise ValueError("insufficient mass")
    return u + (n-sum(u),) + (0,)*(n-len(u)-1)


def step(bits, n):
    """Ordinary A on generation codes at a fixed width n."""
    bits = tuple(bits)
    shorter = bits[:-1]
    if bits and bits[-1]:
        return shorter
    u = decode(shorter)
    a = n-sum(u)
    if a == 1:
        return shorter
    return encode(u+(a-1,))


def back(bits, n):
    """Ordinary inverse on generation codes at a fixed width n."""
    bits = tuple(bits)
    u = decode(bits)
    if sum(u) < n-1:
        return bits+(1,)
    if not u or not u[-1]:
        return bits+(0,) if u else ()
    return encode(u[:-1])+(0,) if len(u)>1 else ()

"""Rank, unrank and jump on the exponential ternary counter."""


def _times(poly, exponent, precision):
    """Multiply a binary polynomial by (1+z)^exponent modulo z^precision."""
    mask = (1 << precision)-1
    bits = exponent & ((1 << (precision-1).bit_length())-1)
    while bits:
        step = bits & -bits
        poly ^= (poly << step) & mask
        bits -= step
    return poly


def _next(full, prefix, length, x, branch, precision):
    """Raise the level by one, dropping one coefficient of precision."""
    e = (length >> 1) & 1
    left = _times(prefix, e, precision)
    total = _times(full, e, precision)
    shifted = _times(total, length, precision)
    if branch == 0:
        nxt = left
        if prefix & 1:
            nxt ^= _times(1, (x+e)//2, precision)
    elif branch == 1:
        nxt = total ^ _times(1, (length+e)//2 + (x+1-e)//2, precision)
    else:
        if not (prefix & 1):
            left ^= _times(1, (x+e)//2, precision)
        nxt = total ^ _times(left, length, precision)
    return (total ^ shifted) >> 1, nxt >> 1


def _walk(n, t, target):
    """The same walk reads balanced-ternary digits or recovers them."""
    if type(n) is not int or n < 0:
        raise ValueError("nonnegative trit count required")
    if target is None:
        t %= 3**n
    length, center, full, prefix = 1, 0, 1, 1
    output = []
    for j in range(n):
        middle = 2*(center & 1)
        outer = 2-middle
        values = (outer, middle, 1) if prefix & 1 else (1, middle, outer)
        if target is None:
            t, branch = divmod(t+1, 3)
        else:
            branch = values.index(target[j])
        output.append(values[branch])
        x = center + length//2 + 1
        if j+1 < n:
            full, prefix = _next(full, prefix, length, x, branch, n-j)
        center += (branch-1)*length
        length *= 3
    return tuple(output), center % length


def unrank(n, time):
    """Trit row after any signed number of full passes from all zeroes."""
    return _walk(n, time, None)[0]


def rank(data):
    """Unique phase in 0..3^n-1 of a row of n trits."""
    return _walk(len(data), None, data)[1]


def jump(data, steps):
    """Signed power of the triangular pass from any initial row."""
    return unrank(len(data), rank(data)+steps)

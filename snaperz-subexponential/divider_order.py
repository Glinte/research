"""Upper limit for base-four divider periods and a word-parallel pulse counter."""

from frontier_divider import Lap


def prefix(bits, mask):
    """Inclusive prefix XOR, from low indices to high indices."""
    j = 1
    while j < mask.bit_length():
        bits ^= bits << j & mask
        j <<= 1
    return bits


def _repeat(p, word):
    d = 4
    m = word.bit_count()
    while m % 4:
        word |= word << p
        p *= 2
        m *= 2
        d //= 2
    return p, word, d


def _planes(p, word):
    mask = (1 << p)-1
    lo = prefix(word, mask) << 1 & mask
    hi = prefix(word & lo, mask) << 1 & mask
    return lo, hi, mask


def _output(b, lo, hi, mask):
    y = (b-3) % 4
    return (lo ^ (0 if y & 1 else mask)) & (hi ^ (0 if y & 2 else mask))


def pulses(z):
    """Yield the period and packed trigger pattern at each prefix, including empty."""
    p = word = 1
    yield p, word
    for b in z:
        if type(b) is not int or not 0 <= b < 4:
            raise ValueError("base-four digits required")
        p, word, _ = _repeat(p, word)
        word = _output(b, *_planes(p, word))
        yield p, word


def lap(z):
    for p, word in pulses(z):
        pass
    return Lap(p, word.bit_count())


def upper(r):
    if type(r) is not int or r < 0:
        raise ValueError("nonnegative length required")
    if r <= 7:
        return (1, 4, 16, 16, 64, 64, 64, 64)[r]
    return 1 << r


def _search(z, p, word, n, forced):
    if p == 1 << n:
        return z + (0,)*(n-len(z))
    if len(z) == n or (len(z) >= 7 and len(z)-(p.bit_length()-1)+forced > 1):
        return None
    p, word, d = _repeat(p, word)
    if len(z) == n-1:
        return z+(0,) if p == 1 << n else None
    planes = _planes(p, word)
    for b in range(d):
        child = _output(b, *planes)
        answer = _search(z+(b,), p, child, n, d == 1)
        if answer:
            return answer
    return None


def witness(n):
    """Find a state with period 2^n, for n>=8. May take exponential time."""
    if type(n) is not int or n < 8:
        raise ValueError("search starts at eight digits")
    return _search((), 1, 1, n, False)

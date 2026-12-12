"""Finite erodible states with independently translatable binary data."""

from collections import Counter
from itertools import accumulate, product

from arithmetic_return_family import inverse_sweep
from critical_shift import encode


def balanced_suffixes():
    """All last 12 cells at a contact in a message, padded left by zeros."""
    words = [encode(bits) for bits in product(range(2), repeat=11)]
    suffixes = set()
    for x in words:
        for i, z in enumerate(accumulate(a-1 for a in x), 1):
            if z == 0:
                suffixes.add(x[max(i-12, 0):i])
    # Six is the first possible contact. A previous group can supply
    # at most six cells. Pad by zeros at the initial boundary.
    end = {x[-6:] for x in words} | {(0,)*6}
    return {(y+x)[-12:] for x in suffixes for y in end}


def inverse_wait(x):
    """The first terminal visit certified by the supplied suffix alone."""
    for j in range(len(x)):
        if x[-1]:
            return j
        x = inverse_sweep(x)
    return None


def certificate():
    return Counter(map(inverse_wait, balanced_suffixes()))


def geometry(k):
    """Return left padding, data groups, right padding in units of 57 cells."""
    if type(k) is not int or k < 209:
        raise ValueError("the clock must be an integer >=209")
    return (k+66)//57, k//209, (k+3*(k//11)+66)//57


def minimum_width(k, event=False, section=16):
    return section+1+57*sum(geometry(k))+(k+1 if event else 0)


def witness(k, bits, n=None, event=False, section=16):
    """Return (x,y,cut) with A^k y = x. For event=True the next event of y is k.

    All variable bits of x occur strictly before cut, and those of y
    at or beyond cut. The construction is individual, never exponential.
    """
    left, size, right = geometry(k)
    if type(section) is not int or section < 16:
        raise ValueError("use a section of width at least sixteen")
    minimum = minimum_width(k, event, section)
    if n is None:
        n = minimum
    if type(n) is not int or n < minimum:
        raise ValueError("insufficient width")
    bits = tuple(bits)
    if len(bits) != 11*size:
        raise ValueError("expected eleven bits per data group")
    message = encode((0,)*(11*left)+bits+(0,)*(11*right))
    x = (section+1,)+(0,)*section+message
    cut = section+1+57*(left+size)
    x += (1,)*(n-len(x))
    y = x
    for _ in range(k):
        y = inverse_sweep(y)
    return x, y, cut

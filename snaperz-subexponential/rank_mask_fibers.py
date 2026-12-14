"""Count traversing pile paths and bound the multiplicity of a mask word."""

from itertools import pairwise
from math import comb

from rank_mask_transport import witness


def supports(n, masks, units=0):
    """Interior supports, given genuine masks and units at the penultimate tick."""
    if len(masks) < 3:
        raise ValueError("the observations need a margin on both sides")
    result = []
    s = units
    for t in range(len(masks) - 2, 0, -1):
        w = sum(witness(*masks[t - 1 : t + 2], i) << i for i in range(n))
        s = w | (s & ~(w << 1))
        result.append(s)
    return result[::-1]


def path_count(n, masks, units=0):
    """Count surviving paths from the first interior time to the last."""
    rows = supports(n, masks, units)
    live = rows[0]
    for old, new in pairwise(rows):
        live = ((live & (old >> 1)) | ((live << 1) & ~old)) & new
    return live.bit_count()


def bound(n, masks, units=0, paired=False):
    """Paired mode counts one specified starting sector."""
    p = path_count(n, masks, units)
    if p <= 1:
        return 1
    r = n - (len(masks) - 2) // 2
    return comb(p - 1 + (r - p) // (1 + paired), p - 1)

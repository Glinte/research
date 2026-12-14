"""Audit the spatial cost of zero-initialized collision decoding."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from rank_strip_entropy import advance, collisions


@dataclass(frozen=True)
class Charge:
    left: int
    end: int
    mass: int


def error_budget(row, steps):
    """Return final excess deficits and the disjoint intervals paying for them.

    Supply a Catalan input, or enough empty sites on the right so every
    suffix has mass at most its length. Sites in a Charge use [left,end).
    """
    if steps < 0:
        raise ValueError("negative horizon")
    n = len(row)
    x = tuple(row)
    estimate = (0,) * n
    for _ in range(steps):
        estimate = advance(estimate, collisions(x))
        x = inverse_sweep(x)
    error = tuple(max(0, v-1)-a for v, a in zip(x, estimate))

    # Park the reduced final row. A zero separates autonomous components.
    intervals = []
    left = carry = 0
    for i, size in enumerate(x):
        carry += size-error[i]
        if carry:
            carry -= 1
        else:
            if amount := sum(error[left:i]):
                intervals.append(Charge(left, i, amount))
            left = i+1
    if carry:
        raise ValueError("the row needs right padding")
    if amount := sum(error[left:]):
        intervals.append(Charge(left, n, amount))
    return error, intervals


def block_surplus(row, k):
    """Sum positive excesses on the k-block partition, including its tail."""
    if k <= 0:
        raise ValueError("nonpositive block size")
    return sum(max(0, sum(row[j:j+k])-min(k, len(row)-j))
               for j in range(0, len(row), k))


def static_example(bits):
    """Odd Catalan rows hiding arbitrarily many independent singletons."""
    row = []
    for bit in bits:
        row.extend((1, 4, 1, 2, 1, 0, bit, 1-bit, 0, 0))
    return (*row, 1)


def correction(masks, row):
    """Unary code only for excesses that the mask-only test cannot certify."""
    from rank_mask_transport import certify

    return "".join("1"*max(0, v-1)+"0" for j, v in enumerate(row)
                   if certify(masks, j) is None)


def corrected(masks, n, bits):
    """Return exact excesses and, if there are no isolated units, the row."""
    from rank_mask_transport import certify

    pos = 0
    excess = []
    lower = []
    for j in range(n):
        v = certify(masks, j)
        if v is None:
            end = bits.index("0", pos)
            v = end-pos
            pos = end+1
        excess.append(v)
        lower.append(v+int(bool(v or (masks[-1] >> j) & 3)))
    if pos != len(bits):
        raise ValueError("leftover correction")
    return tuple(excess), tuple(lower)

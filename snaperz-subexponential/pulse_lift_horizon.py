"""Linear-horizon witnesses for the packed-return and final-tie tests.

Control strings are written in chronological order. Signed columns
expand a formal product of ordinary-minus-clamped steps. Enumerating
all columns, or even all terms of a long column, can take exponential
time. Constructing any single row or unsigned test is polynomial.
"""

from itertools import product

from pulse_lift_basins import clamp
from pulse_lift_extension import inverse, sweep
from pulse_lift_reverse import retract


def compositions(t):
    """Ordered compositions into parts three and four."""
    if t == 0:
        yield ()
    for d in (3, 4):
        if t >= d:
            for tail in compositions(t-d):
                yield (d,)+tail


def rank_bound(t):
    """Number of rows in the constructed diagonal submatrix."""
    counts = [1]
    for j in range(1, t+1):
        counts.append(sum(counts[j-i] for i in (3, 4) if j >= i))
    return counts[t]


def run(x, word):
    k = (1,)*(len(x)-1)
    for letter in word:
        if letter == 'F':
            x = sweep(x, k)
        elif letter == 'H':
            x = clamp(x, k)
        else:
            raise ValueError("use only F and H")
    return x


def _check(parts, m):
    if not parts or any(d not in (3, 4) for d in parts):
        raise ValueError("use a nonempty composition into threes and fours")
    if type(m) is not int or m < 2*sum(parts)+2:
        raise ValueError("the width must be at least twice the sum plus two")


def drop_schedule(parts):
    """Clamped decreases, extended to the full duration."""
    return tuple(a for d in parts for a in ((1,) if d == 3 else (0, 1))) + (
        (1,)*(2*len(parts))
    )


def durations(parts):
    """Successive ordinary tie return times through the same duration."""
    return tuple(a for d in parts for a in ((3,) if d == 3 else (2, 2)))


def middle(parts, m):
    """Tied middle state built by undoing prescribed clamped decreases."""
    _check(parts, m)
    x = (0,)*m
    k = (1,)*(m-1)
    wall = 0
    for bit in reversed(drop_schedule(parts)):
        wall += bit
        x = inverse(x, k, wall)
    return x


def row(parts, m):
    """Fixed-length control prefix reaching the selected middle state."""
    x = middle(parts, m)
    k = (1,)*(m-1)
    letters = []
    for _ in range(m+2*sum(parts)-3):
        y = retract(x, k)
        letters.append('H' if y[-1] == x[-1] else 'F')
        x = y
    if x[-1]:
        raise ArithmeticError("the proved reachability horizon failed")
    return ''.join(reversed(letters))


def endpoint(parts, m):
    """Ordinary state after all the indicated tie returns."""
    _check(parts, m)
    out = [0]*(m-sum(parts))
    for j, d in enumerate(parts):
        out.extend([3*j+2]+[3*j+3]*(d-1))
    return tuple(out)


def column(parts, m, packed=True):
    """Formal control suffix. Each D means F minus H."""
    _check(parts, m)
    mask = 'D'+''.join('FD' if d == 2 else 'HFD' for d in durations(parts))
    return mask+('H'*(m-2) if packed else '')


def expansion(mask):
    """Explicit (sign, word) terms, for small checks."""
    for choices in product('FH', repeat=mask.count('D')):
        it = iter(choices)
        word = ''.join(next(it) if c == 'D' else c for c in mask)
        yield (-1)**choices.count('H'), word

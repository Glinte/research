"""Sharp terminal-gap tests, lifts and native census reductions.

The unit is one ordinary sweep or two ordinary sweeps in the
aligned native sector. See cut-time-native.md.
"""

from dataclasses import dataclass

from cut_time_peaks import extend, grow, power, reflect
from reflection_bridge import contact_reflection_diagonal as reflection


C = (1, 3, 0, 0)
PAIR = (1, 1)


def paired(x, d=1):
    return power(x, 2 * d)


def trailing(y, unit=2):
    i = 0
    while i < len(y) and y[-i - 1] == 1:
        i += 1
    return i // unit


def terminal(y):
    return bool(y and y[-1])


@dataclass(frozen=True)
class Certificate:
    """The bound is attained exactly when the reflected source is supplied."""

    lower: int
    reflected_source: tuple = None


def certify(y, unit=2):
    """Quadratic coordinate work. Input is a terminal on the stated domain."""
    if unit not in (1, 2) or not trailing(y, unit):
        raise ValueError("a terminal endpoint in the specified domain required")
    if len(y) < 2 or not y[-2]:
        return Certificate(1, reflection(power(y, -1)))
    e = grow(y[:-2], (0, 0))
    partner = reflect(e)
    g = (2 * len(e.q) + sum(e.q) - 2) // unit
    return Certificate(g, extend(partner.z, partner.q))


def witness(g, unit=2):
    """An erodible terminal with the specified gap, or None if impossible."""
    if type(g) is not int or g <= 0 or unit not in (1, 2):
        raise ValueError("positive gap and unit in {1,2} required")
    if unit == 1:
        if g == 1:
            return (1,)
        if g % 2 == 0:
            return (1,) * (g // 2 + 1)
        if g >= 9:
            return (2, 0) + (1,) * ((g - 3) // 2)
    elif g % 2:
        return (1,) * (g + 1)
    elif g == 6:
        return PAIR + C + PAIR * 2
    elif g >= 8:
        return C + (1,) * (g - 4)
    return None


def lift(y, h, r=1, j=1, unit=2):
    """Lift an endpoint promised to have gap h. No input arc replay."""
    if (unit not in (1, 2) or any(type(i) is not int for i in (r, h, j)) or
            not 1 <= r <= (h - 1) // 2 or
            not (j == 1 or j == 2 and unit == 2 and r % 3 == 1) or
            y[-unit:] != (1,) * unit):
        raise ValueError("invalid lift parameters")
    l = h + j - 2 * r + 2 - unit
    block = C if unit == 2 else (2, 0)
    return power(y[:-unit] + block * r, unit * (j - 1)) + (1,) * (unit * l)


def native_suffix(l, j):
    """The silent aligned word w_(l,j) of width 2(l+1)."""
    if not 1 <= j < l:
        raise ValueError("require 1 <= j < l")
    return PAIR + paired(PAIR * l, -j)


def insert(y, l, j):
    """Extend one end of a native lower arc if its j holds pass."""
    w = y[:-2] + C
    for _ in range(j - 1):
        w = paired(w)
        if terminal(w):
            return None
    return w + PAIR * l


def cross(fx, h, l, j):
    """Reflected state after h+l+j paired ticks of the lifted interval.

    fx is the reflection of the lower source X. Power is charged at
    most one suffix period plus a remainder, using constant many words.
    """
    w = native_suffix(l, l - j)
    p = w
    for t in range(1, h + 1):
        p = paired(p)
        if p == w:
            p = paired(w, h % t)
            break
    return fx[:-2] + paired(PAIR + p)


def guarded(y):
    """The extra condition on a lower endpoint in the fourth offset."""
    return not (terminal(paired(y)) and terminal(paired(y, 2)))


def census(n, l, g):
    """Multiset of (test, width, length) summands in the native band.

    Test Q denotes a quiet run, G a terminal gap, and T a terminal gap
    with both exterior guards. Impossible widths contribute nothing.
    """
    if n < 2 or n % 2 or not 1 <= l <= n // 2 or not 1 <= g <= 2 * l + 6:
        raise ValueError("expected an even width and the specified gap band")
    d = g - 2 * l
    m = n - 2 * l
    if d == -1:
        terms = [("Q", m, l)]
    elif l == 1:
        terms = []
    elif d == 2:
        terms = [("G", m - 2, l + 1)]
    elif d == 3 and l >= 3:
        terms = [("G", m - 2, l)]
    elif d == 4:
        terms = [("Q", m - 4, l + 3)]
        if l >= 4:
            terms.append(("T", m - 2, l - 1))
    elif d == 5 and l == 2:
        terms = [("G", m - 2, 6)]
    elif d == 6:
        terms = [("G", m - 6, l + 3)]
        if l == 3:
            terms += [("G", m - 2, 7)] * 2
    else:
        terms = []
    return [(key, k, t) for key, k, t in terms if k >= (0 if key == "Q" else 2)]

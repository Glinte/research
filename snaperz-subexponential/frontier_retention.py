"""Two equivalent partial involutions for a saturated arithmetic step."""

from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import retiming_word_fast
from snaperz import sweep


def _word(v):
    v = tuple(v)
    if any(type(a) is not int or a < 0 for a in v):
        raise ValueError("nonnegative integer occupancies required")
    return v


def triangle(v):
    """K(v) = v[0] || I K(v[1:])."""
    x = ()
    for a in reversed(_word(v)):
        x = (a,) + inverse_sweep(x)
    return x


def untriangle(z):
    """Inverse of K."""
    x = _word(z)
    v = []
    while x:
        v.append(x[0])
        x = sweep(x[1:])
    return tuple(v)


def drain_code(z):
    """Numbers of holds before each advance of the right residual."""
    return untriangle(retiming_word_fast(_word(z)))


def marker_walk(v):
    """Left word and excess gains after the full schedule. Literal waits."""
    x = ()
    gain = 0
    for h in _word(v):
        for _ in range(h):
            if x and x[-1]:
                x = inverse_sweep(x[:-1] + (x[-1] + 1,))
            else:
                gain += 1
                x = inverse_sweep(x)
        x = inverse_sweep(x + (1,))
    return x, gain


def retention(v):
    """Return T(v), or None if the head changes. Literal waits."""
    v = _word(v)
    if not v:
        raise ValueError("nonempty schedule required")
    if len(v) != 1 and len(v) % 4 != 3 or any(v[::2]):
        return None
    x, gain = marker_walk(v)
    if gain or not all(x):
        return None
    return tuple(a-1 for a in x)


def erase(v):
    """Compute the same T(v) independently, from the opposite direction."""
    v = _word(v)
    if not v:
        raise ValueError("nonempty schedule required")
    x = tuple(a+1 for a in v)
    out = [0]*len(v)
    while x:
        z = sweep(x)
        if not z[-1]:
            return None
        if z[-1] == 1:
            x = z[:-1]
        elif len(x) == len(v):
            return None
        else:
            out[len(x)] += 1
            x = z[:-1] + (z[-1]-1,)
    return tuple(out)


def short_retention(v):
    """Fast binary-mass classification at every width less than 11."""
    v = _word(v)
    if not 1 <= len(v) <= 10:
        raise ValueError("width 1 through 10 required")
    if any(v[::2]):
        return None
    if len(v) in (1, 3):
        return v
    if len(v) == 7:
        a, b, c = v[1::2]
        if a < 2 and c == a+2:
            return v
        if a >= 2 and c == 0:
            return (0, b+2, 0, a-2, 0, 0, 0)
    return None

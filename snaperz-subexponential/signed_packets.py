"""One added or removed unit on the period-four delay family."""

from delay_cell_families import DelayFamily


BACKGROUND = DelayFamily.compile(2, (2, 0, 0))
SMALL = {4: (1, 3, 1, 1, 0),
         5: (1, 4, 1, 2, 1, 0),
         6: (1, 1, 3, 2, 0, 1, 0),
         7: (1, 1, 4, 1, 1, 0, 0),
         9: (1, 3, 4, 1, 1, 0, 0)}


def period(k, sign):
    if type(k) is not int or k < 0 or sign not in (-1, 1):
        raise ValueError("nonnegative cell count and sign +/-1 required")
    return 4 * k + 10 + 3 * sign


def width(k, sign):
    period(k, sign)
    return k + 5 + (sign > 0)


def coordinate(k, sign, t, i):
    """Arbitrary time and coordinate, without expanding the packet."""
    t %= period(k, sign)
    if not 0 <= i < width(k, sign):
        raise ValueError("coordinate out of range")
    if i == k + 5:
        return 0
    phase = (t - sign) % 4
    if t == 0:
        return BACKGROUND.coordinate(k, 0, i) + sign * (i == 0)
    if t <= k + 2:
        if i >= t + (sign < 0):
            phase = t % 4
        return BACKGROUND.coordinate(k, phase, i)

    turn = k + (9 if sign > 0 else 3)
    if t < turn:
        # Positive packet passes through the short receiver at the right.
        target = k + (3 if t in (k + 3, k + 8) else 4)
    elif t == turn:
        target = k + 2
    else:
        target = k + 1 - (t - turn - 1) // 3
    return BACKGROUND.coordinate(k, phase, i) + sign * (i == target)


def state(k, sign, t=0):
    return tuple(coordinate(k, sign, t, i) for i in range(width(k, sign)))


def witness(d):
    """A positive-surplus word fixed by d sweeps with a permanently empty last cell."""
    if type(d) is not int or d < 4:
        raise ValueError("duration at least four required")
    if not d % 4:
        return SMALL[4]
    if d % 2 == 0:
        d //= 2
    if d == 3:
        return SMALL[6]
    if d in SMALL:
        return SMALL[d]
    if d % 4 == 1:
        return state((d - 13) // 4, 1)
    return state((d - 7) // 4, -1)

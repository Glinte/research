"""Read discharge marks from the reflected left pair on unit-gap stretches."""


def state(right_pile, next_support):
    """Record the first two right neighbors on an empty tick."""
    return (bool(right_pile), bool(next_support), right_pile == 1 and not next_support)


def decode(current, a, h):
    """Return the discharge bit and next state on a valid record.

    Require one preceding zero and a in {0, 1, 3}, with b=1 if a=3.
    The input h is the positive amount received at birth.
    """
    u, v, unit_zero = current
    if a == 0:
        return False, state(h-1, v)
    if a not in (1, 3):
        raise ValueError("unsupported initial absence")
    if not u:
        if h == 1:
            return True, current
        return True, state(0 if a == 1 else 2, h > 2)
    if a == 1:
        return False, state(h, v)
    if unit_zero:
        return True, state(1, h > 1)
    return False, state(2, v)

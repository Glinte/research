"""Recover pile excesses from unlabelled collisions on a strip."""


def collisions(row):
    """Bit i is set at a collision between sites i-1 and i."""
    support = sum(1 << i for i, x in enumerate(row) if x)
    return support & (support << 1)


def isolated_units(row):
    """Single stationary particles invisible to both incident edges at this tick."""
    occupied = sum(1 << i for i, x in enumerate(row) if x)
    units = sum(1 << i for i, x in enumerate(row) if x == 1)
    return units & ~((occupied << 1) | (occupied >> 1))


def advance(excess, mask):
    """One inverse update, using collisions on the input only."""
    result = []
    for i, old in enumerate(excess):
        left = (mask >> i) & 1
        if mask >> (i + 1) & 1:
            result.append(old + 1 - left)
        elif left or i == 0:
            result.append(0)
        else:
            result.append(max(excess[i - 1] - 1, 0))
    return tuple(result)


def restore(width, past, mask, units=0):
    """Read past masks in inverse sweep order and return the final occupancies."""
    excess = (0,) * width
    for earlier in past:
        excess = advance(excess, earlier)
    known = mask | (mask >> 1) | units
    return tuple(x + int(bool(x or known >> j & 1)) for j, x in enumerate(excess))

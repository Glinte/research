"""Transport the signed triple reading one cut to the right in inverse time."""


def encode(left, right):
    """The state forgets right support at G=1."""
    g = max(0, left - 1) + bool(right)
    return g if g < 2 or right else -g


def step(state, v, triple):
    """Given V_i and T_{i+1}, return the new state and V_{i+1}."""
    if state == -1 or v > 1 or triple not in (0, 1):
        raise ValueError("invalid state or letter")
    if state < 0:
        if v or triple:
            raise ValueError("empty right site")
        return 1, state + 1
    if state == 0:
        if v > 0 or triple:
            raise ValueError("zero gap")
        return encode(1 - v, 0), 0
    if v < 0:
        if state > 1 or triple:
            raise ValueError("inconsistent birth")
        return 1 - v, 0
    new = state + triple - v
    if new > 1 and not triple:
        new = -new
    return new, int(triple)


def crossing(piles, i):
    """Read V_i directly from a physical row."""
    if piles[i]:
        return int(i + 1 < len(piles) and all(piles[i - 1 : i + 2]))
    return -max(0, piles[i - 1] - 2)

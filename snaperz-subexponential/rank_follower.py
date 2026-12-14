"""Reconstruct a follower from split bits. See rank-follower.md."""

from rank_anchors import blocked


def splits(y, z):
    """Right split on every row. The terminal exterior is always separated."""
    if z is None:
        return bytearray([1])*len(y)
    return bytearray(a < b for a, b in zip(y, z, strict=True))


def free_bits(y, j, split):
    """Only free stays need to keep their input split."""
    result = bytearray(len(y))
    for t in range(1, len(y)):
        if y[t] == y[t-1] and not j[t]:
            result[t] = split[t-1]
    return result


def restore(y, j, bits, last):
    """First non-U rule, with an explicit split on the final row."""
    result = bytearray(len(y))
    result[-1] = last
    for t in reversed(range(1, len(y))):
        if y[t] < y[t-1]:
            result[t-1] = result[t]
        elif y[t] > y[t-1]:
            result[t-1] = 1
        elif not j[t]:
            result[t-1] = bits[t]
    return result


def follower(y, split, n):
    """Decode follower (position, J) after dropping n+1 rows on the left.

    Inputs are factors of a legal trajectory of width n. Return None
    if there is no tie. The output is then a constant free run whose
    position is not needed to count factors.
    """
    pad = n+1
    if n < 2 or len(y) <= pad or len(y) != len(split):
        raise ValueError("need matching factors longer than the left padding")
    first = next((t for t, bit in enumerate(split) if not bit), None)
    if first is None:
        return None
    result = []
    z = y[first]
    if first >= pad:
        result.extend([(z+1, False)]*(first-pad))
        result.append((z, False))
    for t in range(first+1, len(y)):
        j = z == y[t] and not split[t]
        if z == y[t]:
            z += split[t]
        elif z == y[t]+1:
            z -= 1
        if t >= pad:
            result.append((z, j))
    return result


def cut(paths, i):
    """Position and right split at rank i, with both packed endpoints."""
    y = paths[i]
    return y, splits(y, paths.get(i+1))


def tagged(paths, i):
    """Position and blocked stay, aligned by output time."""
    if i == 1:
        return paths[i], bytearray(len(paths[i]))
    return paths[i], blocked(paths[i-1], paths[i])

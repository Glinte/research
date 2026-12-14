"""Diagonal gates for the signed triple readings at arbitrary width."""

from math import inf


def isolated_birth(previous, row, j):
    """The occupied pair at j-1,j is isolated and j-1 was just empty."""
    return bool(
        not previous[j - 1]
        and not row[j - 2]
        and row[j - 1]
        and row[j]
        and (j + 1 == len(row) or not row[j + 1])
    )


def gate(old_triple, left_triple, triple, extra):
    """When true, the diagonal from the left cut is available."""
    return not (old_triple or left_triple or triple or extra)


def advance(values, left, triples, gates):
    """Advance R (or source costs), with a prescribed left increment."""
    out = [values[0] + left]
    for j, (bit, opened) in enumerate(zip(triples, gates, strict=True), 1):
        value = values[j] + bit
        if opened:
            value = min(value, values[j - 1] + 1)
        out.append(value)
    return out


def envelope(costs, bound):
    """Common increment baseline and bounded offsets for the last cut."""
    base = min(costs)
    prefix = inf
    offsets = []
    for value in costs:
        prefix = min(value, prefix)
        offsets.append(min(bound, prefix - base))
    return base, offsets


def common_exceptions(bound, width, drivers):
    """Yield the baseline increment and a flag covering every variable tick.

    The initial R can be any nondecreasing list with entries in [0,bound].
    Each driver consists of the left increment and the remaining cuts'
    triples and gates. Width counts all the cuts including the leftmost.
    """
    sources = [[0 if i == j else inf for j in range(width)] for i in range(width)]
    base, offsets = envelope([row[-1] for row in sources], bound)
    for driver in drivers:
        sources = [advance(row, *driver) for row in sources]
        new_base, new_offsets = envelope([row[-1] for row in sources], bound)
        assert all(y <= x for x, y in zip(offsets, new_offsets, strict=True))
        yield new_base - base, new_offsets != offsets
        base, offsets = new_base, new_offsets

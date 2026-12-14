"""Finite certificates for the rank of edited collision blocks."""

from snaperz import sweep


def masks(n):
    """Use one-based internal edges in the inverse lap from the packed root."""
    root = (n,) + (0,) * (n - 1)
    histories = {i: bytearray([0]) for i in range(1, n)}
    x = sweep(root)
    while x != root:
        for i, word in histories.items():
            word.append(int(bool(x[i - 1] and x[i])))
        x = sweep(x)
    return {i: w[:1] + w[:0:-1] for i, w in histories.items()}


def binary_rank(rows):
    """Binary rows are strings of bytes 0 and 1, one bit per byte."""
    pivots = {}
    for row in rows:
        x = int.from_bytes(row, "little")
        while x:
            col = x.bit_length()
            if col not in pivots:
                pivots[col] = x
                break
            x ^= pivots[col]
    return len(pivots)


def certify(rows, edits):
    """Certify independence after at most edits Levenshtein edits per row.

    A false result is inconclusive. The edited rows must keep their lengths.
    """
    if edits < 0 or not rows or len({len(r) for r in rows}) != 1:
        raise ValueError("expected nonnegative budget and a nonempty rectangle")
    needed = len(rows) * edits + 1
    width = (len(rows[0]) - 2 * edits) // needed
    size = len(rows) * (2 * edits + 1)
    if width < size:
        return False
    for i in range(needed):
        start = i * width
        if binary_rank(
            row[start + shift:start + shift + width]
            for row in rows for shift in range(2 * edits + 1)
        ) < size:
            return False
    return True


def certified_edges(histories, lengths, count, edits):
    """Certify count independent rows at every grid origin and given length."""
    if count <= 0:
        raise ValueError("expected a positive row count")
    edges = set(histories)
    for h in lengths:
        if h <= 0 or h % 2:
            raise ValueError("expected positive even lengths")
        for i in list(edges):
            w = histories[i]
            interior = len(w) // h - 2
            if interior < count:
                edges.remove(i)
                continue
            starts = [
                h * (1 + (2 * k + 1) * interior // (2 * count)) for k in range(count)
            ]
            for offset in (0, h // 2):
                if not certify(
                    [w[t + offset:t + offset + h // 2] for t in starts], edits
                ):
                    edges.remove(i)
                    break
    return sorted(edges)

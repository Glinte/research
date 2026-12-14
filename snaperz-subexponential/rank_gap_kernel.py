"""Reduced contact alphabets at kernel sections. See rank-gap-kernel.md."""

from typing import NamedTuple

from arithmetic_return_family import CANONICAL_FAMILIES
from carry_return_activation import positions
from rank_prefix_kernel import bridge, powers


class Block(NamedTuple):
    row: tuple
    ticks: int
    peak: int
    mask: int


def tables(kernel=16):
    """Successive widths. Rows and output peaks are in reduced positions."""
    q = CANONICAL_FAMILIES[kernel].q
    if not q:
        raise ValueError("use a kernel with a free run")
    previous = {}
    w = 1
    while True:
        table = powers(w, q)
        current = {}
        for v in table:
            row = positions(v)
            end, ticks, _, high = bridge(v, kernel, table)
            mask = 0
            if w > 1:
                prefix = previous[row[:-1]]
                mask = prefix.mask
                if prefix.peak >= row[-1] - 1:
                    mask |= 1 << (w - 1)
            current[row] = Block(positions(end), ticks, high - kernel, mask)
        yield current
        previous = current
        w += 1


def cycle(table, start):
    x = start
    while True:
        block = table[x]
        yield block
        x = block.row
        if x == start:
            return


def marks(blocks):
    """Cyclic widest letters and shortest lengths of full coverage witnesses."""
    w = len(blocks[0].row)
    last = [-1] * w
    for t, block in enumerate(blocks * 2):
        before = last.copy()
        for j in range(1, w):
            if block.mask >> j & 1:
                last[j] = t
        if t < len(blocks):
            continue
        width = 1
        for j in range(1, w):
            if last[j] == t:
                stop = next((i for i in range(1, w) if last[i] <= before[j]), w)
                if stop > j:
                    width = max(width, stop)
        length = t - min(last[1:]) + 1 if w > 1 and width == w else None
        yield block.row[:width], length


def candidates(blocks):
    """Full-width qualified rows with a strict sub-peak witness."""
    peak = max(b.peak for b in blocks)
    last = max(i for i, b in enumerate(blocks) if b.peak == peak) - len(blocks)
    for j, (row, length) in enumerate(marks(blocks)):
        if blocks[j].peak == peak:
            last = j
        if length and j - last >= length:
            yield row


def census(table):
    w = len(next(iter(table)))
    root = list(cycle(table, (0,) * w))
    alphabet = {row for row, _ in marks(root)}
    seen = set()
    proper = set()
    for x in table:
        if x not in seen:
            blocks = list(cycle(table, x))
            seen.update(b.row for b in blocks)
            proper.update(candidates(blocks))
    return len(root), len(alphabet), sum(len(x) == w for x in alphabet), len(proper)


def guarded(bits, extend=False, kernel=16):
    """Native even kernel example, optionally with a later contacting pair."""
    if kernel not in (2, 4, 8, 16):
        raise ValueError("use an even kernel with a free run")
    length = CANONICAL_FAMILIES[kernel].constant + 2
    guard = (3,) * (length + 2)
    data = tuple(x for bit in bits for x in ((1, 3) if bit else (3, 1)))
    start = (2,) + guard + data
    width = sum(start)
    if not extend:
        return start + (0,) * (width - len(start))
    site = len(start) - 1 + length + 2
    return start + (0,) * (site - len(start)) + (2,) + (0,) * (width + 1 - site)


if __name__ == "__main__":
    from itertools import islice
    import sys

    for w, table in enumerate(islice(tables(), int(sys.argv[1])), 1):
        print(w, len(table), *census(table), flush=True)

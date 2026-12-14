"""Check the combined 256-tick alphabet and projections in rank-flux-separation.md."""

from pathlib import Path
from runpy import run_path
from typing import NamedTuple

gap = run_path(str(Path(__file__).with_name("rank-gap-strip.py")))
moving = gap["base"]


class Record(NamedTuple):
    pair: bytes
    blocks: bytes
    waits: bytes
    gaps: bytes


def read(c):
    """Read the center, including its outgoing gap to the next piece."""
    assert not c.pile[0] and c.pile[-1] and not c.right[-1]
    a = bytearray(s * l for s, l in zip(c.support(), c.left, strict=True))
    pair = bytes(2 * x + s * r for x, s, r in zip(a, c.support(), c.right, strict=True))
    blocks, waits = a.copy(), a.copy()
    visible = []
    for i, (start, end) in enumerate(moving["episodes"](c.pile)):
        hit = a.index(1, start, end)
        u = c.right[start]
        if c.pile[start] == 1 and not u:
            assert end == hit + 1 == start + 1
            continue
        assert start < hit and c.right[start:end].count(0) > 1
        waits[hit] = 3
        blocks[hit] = 3 + 2 * u
        visible.append((i, c.pile[end - 1] > 1))
    (first, transfer), (second, last) = visible
    assert first == 0 and not last
    return Record(
        pair, bytes(blocks), bytes(waits), bytes([2 * (second > 1) + transfer, 0])
    )


def check_pieces():
    # The first coordinate specifies singleton placement and the second specifies U.
    pieces = {(0, y): gap["strip"](0, y) for y in range(2)}
    pieces.update({(x + 1, 2 * y): moving["strip"](x, y) for x, y in moving["TYPES"]})
    gap["check_legal"](pieces)
    for data in pieces.values():
        for c in data.values():
            assert any(c.pile) and not all(c.pile)

    g = [read(pieces[0, y][0]) for y in range(2)]
    m = {(x, y): read(pieces[x + 1, 2 * y][0]) for x, y in moving["TYPES"]}
    assert len({r.pair for r in m.values()}) == 4
    for (x, y), r in m.items():
        assert r.blocks == m[x, 0].blocks and r.waits == r.blocks
        assert r.gaps == bytes([2, 0])
    assert m[0, 0].blocks != m[1, 0].blocks
    assert g[0].blocks != g[1].blocks and g[0].waits == g[1].waits
    assert [r.gaps for r in g] == [bytes([0, 0]), bytes([1, 0])]
    assert len({r.waits for r in (*g, m[0, 0])}) == 2
    assert len({r.blocks for r in (*g, m[0, 0])}) == 3
    return m, g


def distinct(groups, length):
    """Count aligned factors using one code per different fixed-length output."""
    assert len(set(map(len, groups))) == 1
    codes = {word: i for i, word in enumerate(set(groups))}
    data = bytes(codes[word] for word in groups)
    assert data == data[::-1]
    count = len({data[i : i + length] for i in range(len(data) - length + 1)})
    assert count == len(data) - length + 1
    return count


def check_factors(m, g, k):
    p = 2**k + 1
    q = p + 2
    half = p * q // 2
    choices = [(int(i % p == 0), int(i % q == 0)) for i in range(-half, half + 1)]
    pairs = [m[x, y].pair for x, y in choices]
    blocks = [m[x, 0].blocks + g[y].blocks + m[x, 0].blocks for x, y in choices]
    third = []
    for i in range(-p * q, p * q + 1):
        x, y = i % (2 * p) == 0, i % (2 * q) == q
        assert not (x and y)
        third.append(m[0, 0] if x else g[y])
    # Each nonzero bit occupies one arithmetic progression on the gap list.
    for bit, step in ((2, 4 * p), (1, 4 * q)):
        pos = [
            i for i, value in enumerate(b"".join(r.gaps for r in third)) if value & bit
        ]
        assert pos == list(range(pos[0], pos[-1] + 1, step))
    return (
        distinct(pairs, q),
        distinct(blocks, q),
        distinct([r.gaps for r in third], 2 * q),
    )


if __name__ == "__main__":
    m, g = check_pieces()
    print("k pair blocks gaps")
    for k in range(1, 8):
        print(k, *check_factors(m, g, k))

"""Check the score separation on the legal pieces of rank-gap-strip.md."""

from collections import defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

gap = run_path(str(Path(__file__).with_name("rank-gap-strip.py")))
episodes, length = gap["episodes"], gap["LENGTH"]


def read_center(c):
    plain = bytearray(s*l for s, l in zip(c.support(), c.left, strict=True))
    earlier, sparse = plain.copy(), plain.copy()
    for start, end in episodes(c.pile):
        hit = plain.index(1, start, end)
        u = c.right[start]
        visible = c.pile[start] > 1 or u
        q = visible and end-start > 1
        w = visible and hit-start+c.pile[start] > 1
        earlier[hit] += 2*q+4*w+u
        sparse[hit] += 2*q+4*w+(hit > start)
    return bytes(earlier), bytes(sparse)


def readings(c):
    """Select visible episodes born in the middle piece, using both flanks."""
    previous = None
    for start, end in episodes(c.pile):
        if start >= 2*length:
            break
        u = c.right[start]
        if c.pile[start] == 1 and not u:
            continue
        if start >= length:
            assert previous is not None and end < 3*length
            hidden = any(c.pile[previous:start])
            wait = c.left.index(1, start, end)-start
            multi = c.right[start:end].count(0) > 1
            adjusted = multi or not (u and c.right[end])
            yield end-start, (hidden, u, wait, adjusted)
        previous = end


def check_classes(pieces):
    for site in gap["SITES"]:
        grouped = defaultdict(set)
        for before, current, after in product(pieces, repeat=3):
            c = pieces[before][site].join(pieces[current][site]).join(pieces[after][site])
            at = list(readings(c))
            assert at
            if site:
                for m, fields in at:
                    grouped[m].add(fields)
            else:
                x, y = current
                assert len(at) == 2
                for index, (m, fields) in enumerate(at):
                    for parity in (0, 1):
                        if (x and parity) or (y and not parity):
                            continue
                        phase = (2*(parity+1)+index) % 4
                        grouped[m, phase].add(fields)
        for values in grouped.values():
            hidden, u, wait, adjusted = zip(*values, strict=True)
            assert not any(hidden) or not any(u)
            assert len(set(wait)) == 1 or len(set(adjusted)) == 1


def check():
    pieces = {pair: gap["strip"](*pair) for pair in gap["LEGAL"]}
    gap["check_legal"](pieces)
    check_classes(pieces)
    center = {key: read_center(data[0]) for key, data in pieces.items()}
    codes = {word: i for i, word in enumerate({a for a, _ in center.values()})}
    assert len(codes) == 3
    assert center[0, 0][1] == center[0, 1][1] != center[1, 0][1]
    print("k pieces factors")
    for k in range(1, 8):
        p = 2**k+1
        q = p+2
        data = bytes(codes[center[i % (2*p) == 0, i % (2*q) == q][0]]
                     for i in range(-p*q, p*q+1))
        assert data == data[::-1]
        factors = {data[i:i+2*q] for i in range(len(data)-2*q+1)}
        assert len(factors) == len(data)-2*q+1
        print(k, len(data), len(factors))


if __name__ == "__main__":
    check()

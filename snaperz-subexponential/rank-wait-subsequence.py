"""Recover all retained waits from just the Q wait list on packed laps."""

import argparse
from collections import Counter
from itertools import pairwise
from typing import NamedTuple

from snaperz import sweep


class Hit(NamedTuple):
    first: int
    end: int
    positive: bool
    long: bool


def inverse_columns(n):
    root = (n,)+(0,)*(n-1)
    rows = []
    x = sweep(root)
    while x != root:
        rows.append(x)
        x = sweep(x)
    rows.append(root)
    return [bytes(c) for c in zip(*reversed(rows), strict=True)]+[bytes(len(rows))]


def inputs(left, center, right):
    """Use the piles only here. The expected list has one entry per retained run."""
    mask = bytearray(len(center))
    expected = []
    assert center[0] == 0
    for birth, height in enumerate(center):
        if not height or center[birth-1]:
            continue
        end = center.find(0, birth)
        if end == -1:
            end = len(center)
        first = next(t for t in range(birth, end) if left[t])
        wait = first-birth
        visible = height > 1 or right[birth] > 0
        long = visible and end-birth > 1
        mask[first:end] = bytes([1])*(end-first)
        mask[first] += 2*(wait > 0)+4*long
        if not wait or visible:
            expected.append((wait, long))
    return mask, expected


def hits(mask):
    """Read only first-hit letters and collision runs."""
    runs = []
    pos = 0
    while pos < len(mask):
        if not mask[pos]:
            pos += 1
            continue
        end = mask.find(0, pos)
        if end == -1:
            end = len(mask)
        runs.append(Hit(pos, end, bool(mask[pos] & 2), bool(mask[pos] & 4)))
        pos = end
    return runs


def right_gaps(c):
    """Return Z from the next site's incoming hits, ignoring its Q marks."""
    groups = []
    for x in hits(c):
        if groups and x.first == groups[-1][1]:
            groups[-1] = groups[-1][0], x.end+1
        else:
            groups.append((x.first-1+x.positive, x.end+1))
    return [(g-groups[i-1][1]) % len(c) for i, (g, _) in enumerate(groups)]


def blocks(values, terminals):
    """Successive records on the cyclic list, ending at each indicated slot."""
    ends = [i+1 for i, value in enumerate(terminals) if value]
    if not ends:
        return []
    return [tuple(values[ends[-1]:]+values[:ends[0]]),
            *(tuple(values[i:j]) for i, j in pairwise(ends))]


def pairs(mask):
    kept = [h for h in hits(mask) if not h.positive or h.long]
    anchors = [h for h in kept if h.long]
    r = [(h.first-kept[i-1].end) % len(mask) for i, h in enumerate(kept)]
    g = [(h.first-anchors[i-1].end) % len(mask) for i, h in enumerate(anchors)]
    b = blocks(r, [h.positive for h in kept])
    k = blocks(g, [h.positive for h in anchors])
    return kept, r, g, list(zip(b, k, strict=True))


def unpack(b, k):
    """Read Q only from B and K by matching cumulative positive lengths."""
    cuts = []
    index = remaining = 0
    for gap in b:
        if remaining == 0:
            remaining = k[index]+1
            index += 1
        remaining -= gap+1
        assert remaining >= 0
        cuts.append(remaining == 0)
    assert remaining == 0 and index == len(k) and cuts[-1]
    return cuts


def recover(r, selected, long_waits):
    """Reconstruct the numerical waits on all retained episodes from positive ends."""
    forward = blocks(r, selected)
    backward = blocks([r[-i] for i in range(len(r))], selected[::-1])
    positive = list(filter(bool, long_waits))
    if not forward:
        assert not positive
        return [0]*len(r)
    previous = positive[-1]
    reconstructed = []
    for front, back, current in zip(forward, backward, positive, strict=True):
        assert len(front) == len(back)
        change = sum(front)-sum(back)
        assert change == current-previous
        reconstructed.extend([0]*(len(front)-1))
        previous += change
        reconstructed.append(previous)
    tail = selected[::-1].index(True)
    return reconstructed[tail:]+reconstructed[:tail]


def one_bit(kept, waits, stats):
    """Rebuild the reduced list with one optional zero per positive wait."""
    q = [x.long for x in kept]
    if not any(waits):
        return list(zip(waits, q, strict=True))
    records = blocks(q, waits)
    reflected = blocks(q[::-1], waits)
    positive = filter(bool, waits)
    out = []
    for front, back, w in zip(records, reflected, positive, strict=True):
        size = len(front)
        optional = size > 1 and front[0]
        stats["optional"] += optional
        assert len(back) == size
        if size > 1:
            assert front[1:-1] == back[:-2]
            out.append((0, optional))
            out.extend((0, bit) for bit in back[:-2])
        out.append((w, True))
    tail = len(kept)-1-max(i for i, a in enumerate(waits) if a)
    return out[tail:]+out[:tail]


def decode(mask, c, long_waits, stats):
    kept, r, g, bk = pairs(mask)
    waits = recover(r, [h.positive for h in kept], long_waits)
    assert len(kept) == len(waits)
    for i, a in enumerate(waits):
        assert r[i]-r[-i % len(r)] == a-waits[i-1]
    z = right_gaps(c)
    assert [s-t for s, t in zip(g, z, strict=True)] == long_waits
    bu = list(zip(blocks(r, waits), filter(bool, waits), strict=True))
    ku = list(zip(blocks(g, long_waits), filter(bool, long_waits), strict=True))
    stats["kept"] += len(kept)
    stats["long"] += len(g)
    stats["positive"] += len(bk)
    out = []
    for (b, k), (br, u), (kg, v) in zip(bk, bu, ku, strict=True):
        assert b == br and k == kg and u == v
        stats["longest"] = max(stats["longest"], len(b))
        codes = unpack(b, k)
        out.extend((0, q) for q in codes[:-1])
        out.append((u, codes[-1]))
    if not bk:
        stats["empty"] += 1
        return [(0, x.long) for x in kept]
    tail = len(kept)-1-max(i for i, h in enumerate(kept) if h.positive)
    return out[tail:]+out[:tail]


def check(n):
    columns = inverse_columns(n)
    stats = Counter()
    previous = None
    for j in range(1, n+1):
        if j < n:
            mask, truth = inputs(*columns[j-1:j+2])
        else:
            mask, truth = bytearray(len(columns[0])), []
        if previous is not None:
            incoming, expected = previous
            long_waits = [a for a, q in expected if q]
            actual = decode(incoming, mask, long_waits, stats)
            assert actual == expected
            kept = [h for h in hits(incoming) if not h.positive or h.long]
            assert one_bit(kept, [a for a, _ in actual], stats) == expected
        previous = mask, truth
    return n, len(columns[0]), *(stats[key] for key in FIELDS)


FIELDS = ["kept", "long", "positive", "longest", "empty", "optional"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("n period", *FIELDS)
    for n in args.widths or range(2, 37):
        print(*check(n), flush=True)

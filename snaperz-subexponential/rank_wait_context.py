"""Check unmarked Q code lengths from forward, reflected and outgoing masks."""

import argparse
from collections import Counter
from typing import NamedTuple

from rank_wait_positive import reference


class Block(NamedTuple):
    shared: tuple
    optional: bool
    code: tuple


def encoding(mask, right, expected):
    """Use expected only for checking. All indexing starts at zero."""
    runs = reference["hits"](mask)
    kept = [h for h in runs if not h.positive or h.long]
    cut = [h.positive and not kept[(i+1) % len(kept)].positive for i, h in enumerate(kept)]
    if not any(cut):
        return []
    size = len(kept)
    # Rotate to an ordinary episode immediately after a positive wait.
    start = (size-cut[::-1].index(True)) % size
    gaps = [(h.first-kept[i-1].end) % len(mask) for i, h in enumerate(kept)]
    reverse = [gaps[-i] for i in range(size)]
    q = [h.long for h in kept]
    b = [h.end-h.first for h in kept]
    # The outgoing word has no labels distinguishing the positive wait positions.
    c = reference["hits"](right)
    groups = []
    for h in c:
        if groups and groups[-1][1] == h.first:
            groups[-1] = groups[-1][0], h.end+1
        else:
            groups.append((h.first-1+h.positive, h.end+1))
    readings = [((a-groups[i-1][1]) % len(mask), z-a) for i, (a, z) in enumerate(groups)]
    pivot = sum(q[:start])
    readings = readings[pivot:]+readings[:pivot]
    blocks = reference["blocks"](list(range(size)), cut)
    actual = expected[start:]+expected[:start]
    prior = first = 0
    out = []
    sums = []
    for indices in blocks:
        t = next(j for j, i in enumerate(indices) if kept[i].positive)
        assert t >= 1
        internal = tuple((gaps[i], q[i]) for i in indices[1:t])
        assert internal == tuple((reverse[i], q[-i % size]) for i in indices[1:t])
        units = tuple(b[indices[j-1]] for j in range(1, t) if gaps[indices[j]] == 1)
        assert units == tuple(b[-1-indices[j]] for j in range(1, t)
                              if reverse[indices[j]] == 1)
        next_gap = (indices[-1]+1) % size
        span = sum(gaps[i] for i in indices[t:])+gaps[next_gap]
        assert span == sum(reverse[i] for i in indices[t:])+reverse[next_gap]
        shared = (internal, units, len(indices)-t, span)
        w = total = 0
        word = []
        for j, i in enumerate(indices):
            if j:
                w += gaps[i]-reverse[i]
            assert (w, q[i]) == actual[first+j]
            total += gaps[i]+1-w
            if q[i]:
                word.append((total-1, w+b[i]))
                total = 0
        assert readings[prior:prior+len(word)] == word
        out.append(Block(shared, q[indices[0]], tuple(word)))
        prior += len(word)
        first += len(indices)
        # One positive-ending record through the first positive, then singletons.
        for j in range(t, len(indices)):
            record = indices[:t+1] if j == t else [indices[j]]
            part = word[:len(word)-(len(indices)-t-1)] if j == t else [word[j-len(indices)]]
            d = sum(gaps[i] for i in record)
            back = sum(reverse[i] for i in record)
            e = sum(z+1 for z, m in part)-len(record)
            sums.append((d, back, e, expected[indices[j]][0]))
    assert prior == len(readings) and first == size
    for i, (d, back, e, w) in enumerate(sums):
        assert d-e == w and back-e == sums[i-1][3]
        assert sums[i-1][0]-back == sums[i-1][2]-e
    return out


def conflicts(blocks, radius):
    """Group at fixed shared neighborhoods by exact shorter code with both margins."""
    n = len(blocks)
    if not n:
        return set()
    h = [b.shared for b in blocks]
    c = [x for b in blocks for x in b.code]
    seen = {}
    bad = set()
    pos = 0
    for i, b in enumerate(blocks):
        a = tuple(h[t % n] for t in range(i-radius, i+radius+1))
        stop = pos+len(b.code)-b.optional
        z = tuple(c[t % len(c)] for t in range(pos-radius, stop+radius))
        key = a, z
        if key in seen:
            j = seen[key]
            if b.optional != blocks[j].optional:
                bad.add(key)
        else:
            seen[key] = i
        pos += len(b.code)
    return bad


def check(n, radii):
    columns = reference["inverse_columns"](n)
    stats = Counter()
    previous = None
    for j in range(1, n+1):
        if j < n:
            mask, truth = reference["inputs"](*columns[j-1:j+2])
        else:
            mask, truth = bytearray(len(columns[0])), []
        if previous is not None:
            incoming, expected = previous
            data = encoding(incoming, mask, expected)
            stats["blocks"] += len(data)
            stats["optional"] += sum(b.optional for b in data)
            for radius in radii:
                bad = conflicts(data, radius)
                stats[radius] += len(bad)
                if not bad:
                    break
        previous = mask, truth
    return n, *(stats[f] for f in ("blocks", "optional", *radii))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    radii = [0, 1, 2, 4, 8, 16, 32, 64]
    print("n blocks optional", *radii)
    for n in args.widths or range(2, 37):
        print(*check(n, radii), flush=True)

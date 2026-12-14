"""Verify the inter-drop count criterion directly from plain collision masks."""

import argparse
from collections import Counter

from rank_wait_positive import reference


def counts(a, c):
    """No support, visibility, wait or episode information enters this scan."""
    drops = [t for t, bit in enumerate(a) if bit and not a[(t+1) % len(a)]]
    x, y = [], []
    for i, t in enumerate(drops):
        start = drops[i-1] if i else drops[-1]-len(a)
        total = sum(bool(a[j] and (c[j-1] or c[j])) for j in range(start+1, t+1))
        x.append(t-start-total)
        y.append(total)
    return x, y


def retained(a, c):
    """Scan just the right mask to identify the removed hits independently."""
    n = len(a)
    keep = bytes(bit and (c[i] or not c[i-1]) for i, bit in enumerate(a))
    ends = bytes(c[i-1] and not c[i] and not c[(i+1) % n] for i in range(n))
    assert all(x+y == z for x, y, z in zip(keep, ends, a, strict=True))
    return ends


def decode(s, x, y):
    """Use only the supplied count lists and the site support."""
    episodes = list(reference["hits"](s))
    yes = []
    for i, (episode, other, hits) in enumerate(zip(episodes, x, y, strict=True)):
        m = episode.end-episode.first
        d = (episode.end-episodes[i-1].end) % len(s) or len(s)
        assert other+hits == d
        q = bool(hits)
        b = hits if q else 1
        yes.append((d-b, m-b, b, q))
    return yes


def check(n):
    columns = reference["inverse_columns"](n)
    stats = Counter()
    for j in range(1, n):
        left, center, right = columns[j-1:j+2]
        s = bytes(map(bool, center))
        a = bytes(bool(l and z) for l, z in zip(left, center, strict=True))
        c = bytes(bool(z and r) for z, r in zip(center, right, strict=True))
        x, y = counts(a, c)
        marks = retained(a, c)
        rows = decode(s, x, y)
        occupied = reference["hits"](s)
        incoming = reference["hits"](a)
        for i, (episode, hit) in enumerate(zip(occupied, incoming, strict=True)):
            birth = episode.first
            visible = center[birth] > 1 or right[birth] > 0
            assert episode.end == hit.end
            r = (hit.first-incoming[i-1].end) % len(s)
            b = hit.end-hit.first
            wait = hit.first-birth
            q = visible and episode.end-birth > 1
            w = visible and wait+center[birth] > 1
            assert marks[hit.end-1] == q
            assert rows[i] == (r, wait, b, q)
            assert rows[-1-i][3] == w
            assert r-rows[-i][0] == wait-rows[i-1][1]
            stats["episodes"] += 1
            stats["zero"] += y[i] == 0
            stats["one"] += y[i] == 1
            stats["long"] += y[i] > 1
    return n, *(stats[f] for f in FIELDS)


FIELDS = ["episodes", "zero", "one", "long"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("n", *FIELDS)
    for width in args.widths or range(2, 37):
        print(*check(width), flush=True)

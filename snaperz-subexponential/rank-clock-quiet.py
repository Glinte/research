"""Check quiet strips on Catalan cycles and a driven six-cut example."""

from collections import Counter
from itertools import product

from arithmetic_return_family import inverse_sweep
from snaperz import states


def cycle(root):
    rows = [root]
    while (row := inverse_sweep(rows[-1])) != root:
        rows.append(row)
    return rows


def adjusted(rows, i):
    """Use one reverse scan for the remaining hit count on each episode."""
    n = len(rows)
    start = next((t for t, x in enumerate(rows) if not x[i]), None)
    if start is None:
        return bytes(sum(x[:i]) + 1 for x in rows)
    mass = bytearray(n)
    hits = 0
    for t in range(start, start - n, -1):
        row = rows[t]
        hits = hits + (row[i - 1] > 0) if row[i] else 0
        assert bool(hits) == bool(row[i])
        mass[t] = sum(row[:i]) + hits
    return bytes(mass)


def episodes(rows, i, left, right, counts):
    """Read lengths and discharge counts directly from positive runs."""
    p = len(rows)
    for t, row in enumerate(rows):
        if not row[i] or rows[t - 1][i]:
            continue
        length = hits = discharges = 0
        j = t
        quiet = left[t - 1] == left[t] and right[t - 1] == right[t]
        while rows[j][i]:
            length += 1
            hits += rows[j][i - 1] > 0
            discharges += rows[j][i + 1] == 0
            k = (j + 1) % p
            quiet &= left[k] == left[t] and right[k] == right[t]
            j = k
        if quiet:
            c = right[t] - left[t]
            assert c >= 0 and hits == row[i]
            assert length == c + 1 + (discharges - 1) * (c + hits)
            counts["episodes"] += 1
            counts["multiple"] += discharges > 1


def windows(rows, r, masses, charged, counts):
    n, p = len(rows[0]), len(rows)
    start = sorted(set.union(*charged[r - 6 : r + 1]))
    margin = 4 * (n + 2)
    if start:
        end = start[1:] + [start[0] + p]
    else:
        start, end = [0], [max(3 * margin, 3 * p)]

    best = None
    for a, b in zip(start, end, strict=True):
        if b - a < 3 * margin:
            continue
        counts["windows"] += 1
        word = bytes(sum(rows[t % p][:r]) for t in range(a + margin, b - margin))
        period = next(q for q in range(1, n + 3) if word[q:] == word[:-q])
        counts["varying"] += period > 1
        if period > 1 and (best is None or b - a > best[0]):
            diffs = tuple(masses[i + 1][a] - masses[i][a] for i in range(r - 6, r))
            best = b - a, r, a, period, diffs
    return best


def check(rows, counts):
    n = len(rows[0])
    counts["cycles"] += 1
    counts["rows"] += len(rows)
    masses = [b""] + [adjusted(rows, i) for i in range(1, n)]
    charged = [{t for t, m in enumerate(word) if m != word[t - 1]} for word in masses]
    for i in range(1, n - 1):
        episodes(rows, i, masses[i], masses[i + 1], counts)
    examples = (windows(rows, r, masses, charged, counts) for r in range(7, n))
    return max(filter(None, examples), default=None)


def block(z):
    x = (2, 0, 6, 0, 4, 0, 2, 0) + (0,) * 6
    rows = []
    for t in range(7 + z):
        rows.append(x)
        assert sum(x) == 14 and all(sum(x[:i]) >= i for i in range(1, 15))
        if t % 2 == 0:
            assert x[0] % 2 == 0 and x[-1] == 0
        for i in range(1 - t % 2, 13, 2):
            a, b = x[i : i + 2]
            assert (a == 0 and b % 2 == 0) or (a % 2 == b % 2 == 1)
        x = inverse_sweep(x)
        if z == 7 and t in (8, 10):
            assert rows[-1][:2] == (8, 0) and x[:2] == (1, 7)
            x = (7, 1) + x[2:]
    assert x == rows[0]
    assert all(any(row[i] == 0 for row in rows) for i in range(2, 8))
    return rows


def example():
    a, b = block(3), block(7)
    for first, second in product((a, b), repeat=2):
        rows = first + second
        for i, m in enumerate((8, 8, 12, 12, 14, 14), 2):
            assert set(adjusted(rows, i)) == {m}
    words = ["".join(str(int(x[6] * x[7] > 0)) for x in rows) for rows in (a, b)]
    assert words[0] + words[1] != words[1] + words[0]
    print("driven masks", *words)


if __name__ == "__main__":
    example()
    small = Counter()
    for width in range(1, 11):
        seen = set()
        for root in states(width):
            if root not in seen:
                orbit = cycle(root)
                seen.update(orbit)
                check(orbit, small)
    print("through width 10", dict(small))

    packed = Counter()
    for width in (21, 22, 27, 28, 30, 32, 34, 36, 38, 40):
        witness = check(cycle((width,) + (0,) * (width - 1)), packed)
        if witness:
            print("width", width, "length, right, start, period, differences", witness)
    print("packed", dict(packed))

"""Check the strip and pulse bounds on literal packed trajectories."""

from collections import Counter
from itertools import pairwise
from math import lcm
from pathlib import Path
from runpy import run_path

quiet = run_path(str(Path(__file__).with_name("rank-clock-quiet.py")))


def passages(rows, adjusted, counts):
    n, period = len(rows[0]), len(rows)
    for t, row in enumerate(rows):
        landings = set()
        for i, h in enumerate(row):
            if h < 2:
                continue
            counts["piles"] += 1
            right = n - sum(row[: i + 1])
            v = t
            negative = []
            for j in range(1, h):
                target = i + j
                while rows[v % period][target]:
                    v += 1
                    assert v < t + n
                v += 1
                assert v - t <= j + right
                assert (v, target) not in landings
                landings.add((v, target))
                x = rows[v % period]
                assert x[target] >= h - j
                assert v - t == j + sum(x[: target + 1]) - sum(row[: i + 1])
                b = adjusted[target][v % period] - sum(x[:target])
                negative.append(max(0, x[target] - b))
            negative.pop()
            assert sum(negative) >= (h - 2) ** 2 // 4 - right
            for threshold in range(1, h // 2):
                count = sum(x >= threshold for x in negative)
                assert count >= (h - 1 - 2 * threshold) // 2 - right // (threshold + 1)
        counts["births"] += len(landings)


def separators(rows, sites):
    """Select all cuts inside the quiet sevens with the source word shape."""
    n = len(rows[0])
    cuts = {0: 1}
    for i in sorted(sites):
        word = bytes(sum(x[:i]) for x in rows)
        support = bytes(x[i] > 0 for x in rows)
        b = max(word) - min(word)
        q = b + 2 if b else 1
        if word[q:] != word[:-q] or support[q:] != support[:-q]:
            continue
        if b:
            flux = sorted(word[t] - word[t + 1] for t in range(q))
            if flux != [-1] * b + [0, b]:
                continue
        cuts[i] = q
    cuts[n] = 1
    return list(cuts.items())


def crosses(rows, i, t, right):
    """Follow a large pile to its first discharge across the right cut."""
    n = len(rows[0])
    start_rank = sum(rows[t][: i + 1])
    j, v = i, t
    while j + 1 < right or rows[v][right]:
        if not rows[v][j + 1]:
            j += 1
        v += 1
        assert v - t < 2 * n
    assert j == right - 1
    assert rows[v][j] > 1
    assert v - t == right - 1 - i + sum(rows[v][:right]) - start_rank
    return v


def strip(rows, left, p, right, q, counts):
    n, d = len(rows[0]), right - left
    phases = lcm(p, q)
    if p > d + 2:
        assert right < n and p % q == 0
        pulses = [t for t in range(2 * p) if not rows[t][left]]
        assert len(pulses) == 2
        a, b = [crosses(rows, left, s + 1, right) for s in pulses]
        assert b - a == p
        counts["alignments"] += 1

    seen = {}
    repeat = None
    for t, x in enumerate(rows):
        key = (t % phases, x[left:right])
        if repeat is None and key in seen:
            repeat = t - seen[key]
        seen[key] = t
        if t >= len(rows) - 2 * n - 2:
            continue
        last = len(rows)
        for i in range(left, right):
            assert x[i] <= q - 1 + right - i
            if x[i] > right - i:
                v = crosses(rows, i, t, right)
                assert v < last and v - t <= d * q + d * (d - 1) // 2
                last = v
                counts["pulses"] += 1

    if repeat is not None:
        assert all(
            a[left:right] == b[left:right]
            for a, b in zip(rows, rows[repeat:], strict=False)
        )
        counts["repeating"] += 1
    counts["strips"] += 1
    return repeat is None


def windows(rows, adjusted, counts):
    n, period = len(rows[0]), len(rows)
    margin = 4 * (n + 2)
    if period < 3 * margin:
        return
    changes = [{t for t, v in enumerate(w) if w[t - 1] != v} for w in adjusted]
    starts = {(0, period)}
    for r in range(7, n):
        hits = sorted(set.union(*changes[r - 6 : r + 1]))
        if hits:
            for a, b in zip(hits, hits[1:] + [hits[0] + period], strict=True):
                if b - a >= 3 * margin:
                    starts.add((a, b))

    for a, b in sorted(starts):
        core = [rows[t % period] for t in range(a + margin, b - margin)]
        charged = {
            i
            for i in range(1, n)
            if any(0 < (t - a) % period < b - a for t in changes[i])
        }
        blocks = [
            set(range(r - 6, r + 1))
            for r in range(7, n)
            if charged.isdisjoint(range(r - 6, r + 1))
        ]
        cuts = separators(core, set().union(*blocks))
        assert all(block.intersection(dict(cuts)) for block in blocks)
        bound = max(r - l for (l, _), (r, _) in pairwise(cuts))
        assert max(dict(cuts).values()) <= 2 * bound + 2
        unique = [strip(core, l, p, r, q, counts) for (l, p), (r, q) in pairwise(cuts)]
        assert any(unique)
        counts["windows"] += 1


if __name__ == "__main__":
    total = Counter()
    for width in (21, 22, 27, 28, 30, 32, 34, 36, 38, 40):
        trajectory = quiet["cycle"]((width,) + (0,) * (width - 1))
        masses = [b""] + [quiet["adjusted"](trajectory, i) for i in range(1, width)]
        passages(trajectory, masses, total)
        windows(trajectory, masses, total)
    print(dict(total))

"""Local period and short charge-window checks for rank-clock-bursts.md."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

quiet = run_path(str(Path(__file__).with_name("rank-clock-quiet.py")))


def collision_runs(rows, i):
    """Length of the consecutive left hits starting at each row, cyclically."""
    hit = bytes(bool(x[i - 1] and x[i]) for x in rows)
    first = hit.index(0)
    out = bytearray(len(rows))
    run = 0
    for t in range(first, first - len(rows), -1):
        run = run + 1 if hit[t] else 0
        out[t] = run
    return bytes(out)


def source(rows, i, limit):
    """Recognize the two source shapes without using adjusted mass."""
    mass = bytes(sum(x[:i]) for x in rows)
    support = bytes(bool(x[i]) for x in rows)
    width = max(mass) - min(mass)
    p = width + 2 if width else 1
    if p > limit or mass[p:] != mass[:-p] or support[p:] != support[:-p]:
        return None
    if width:
        flux = [a - b for a, b in pairwise(mass[: p + 1])]
        pattern = [width, 0] + [-1] * width
        if not any(flux == pattern[u:] + pattern[:u] for u in range(p)):
            return None
    return p


def local_windows(rows, changes, runs, counts):
    n, period = len(rows[0]), len(rows)
    for j in range(1, n - 6):
        sites = range(j, j + 7)
        marks = sorted(set.union(*(changes[i] for i in sites)))
        if not marks:
            marks = [0]
        for a, end in zip(marks, marks[1:] + [marks[0] + period], strict=True):
            if end - a < 24:
                continue
            bound = max(
                min(runs[i][t % period], end - t) for i in sites for t in range(a, end)
            )
            margin = 4 * (bound + 2)
            if end - a < 3 * margin:
                continue
            core = [rows[t % period] for t in range(a + margin, end - margin)]
            periods = [source(core, i, bound + 2) for i in sites]
            assert any(periods)
            counts["windows"] += 1
            counts["short"] += end - a < 12 * (n + 2)
            counts["pulse_only"] += 1 not in periods


def check_piles(rows, changes, counts):
    """Find an explicit b-chain for every tested pile above 3b."""
    n, period = len(rows[0]), len(rows)
    charged = [0] * period
    for i, marks in enumerate(changes):
        for t in marks:
            charged[t] |= 1 << i
    for t, row in enumerate(rows):
        for i, pile in enumerate(row):
            width = (pile - 1) // 3
            if width < 7:
                continue
            # A stronger observed witness suffices for every smaller b.
            # Only the next n transitions are used on these sample widths.
            assert n <= 16 * 7 * 7
            marks = 0
            for wait in range(1, n + 1):
                marks |= charged[(t + wait) % period]
                # Bits of starts of seven-site blocks containing a charge.
                starts = 0
                for shift in range(7):
                    starts |= marks >> shift
                valid = starts
                for shift in range(1, width - 6):
                    valid &= starts >> shift
                valid &= (1 << (n - width + 1)) - 1
                if valid >> (i + 1):
                    break
            else:
                raise AssertionError((n, t, i, pile))
            counts["piles"] += 1
            counts["largest_b"] = max(counts["largest_b"], width)
            counts["longest_wait"] = max(counts["longest_wait"], wait)


def starts(rows, changes, runs, counts):
    """Track births through one lap and compare neighboring retained sites."""
    n = len(rows[0])
    born = [0] * n
    for t, row in enumerate(rows):
        for i in range(1, n):
            if row[i] and not rows[t - 1][i]:
                born[i] = t
        last = None
        for i in range(1, n):
            if not runs[i][t]:
                last = None
                continue
            assert runs[i][t] == 1 + runs[i + 1][t]
            if not runs[i + 1][t]:
                continue
            assert born[i] != born[i + 1]
            if born[i] < born[i + 1]:
                assert i > 1 and born[i - 1] >= born[i + 1]
                continue
            h = rows[born[i]][i]
            assert t - born[i] < 2 * n and h <= row[i]
            if row[i] < runs[i][t]:
                assert born[i] in changes[i]
                counts["forced"] += 1
            if last:
                interval = i - last
                assert 1 <= interval <= 2
                delta = born[last] - born[i]
                assert delta >= 0
                assert row[last + 1] == (h if interval == 1 else 1) + delta
                counts["drops"] += 1
            last = i
            counts["retained"] += 1


def check(n, counts):
    rows = quiet["cycle"]((n,) + (0,) * (n - 1))
    runs = [bytes(len(rows))]
    changes = [set()]
    for i in range(1, n):
        word = quiet["adjusted"](rows, i)
        changes.append({t for t, value in enumerate(word) if value != word[t - 1]})
        runs.append(collision_runs(rows, i))
    runs.append(bytes(len(rows)))
    for left, right in pairwise(runs):
        assert all(a <= b + 1 for a, b in zip(left, right, strict=True))
        counts["adjacent"] += len(rows)
    local_windows(rows, changes, runs, counts)
    check_piles(rows, changes, counts)
    starts(rows, changes, runs, counts)


if __name__ == "__main__":
    total = Counter()
    for width in (21, 22, 27, 28, 30, 32, 34, 36, 38, 40):
        check(width, total)
    print(dict(total))

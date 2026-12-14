"""Direct checks of the common observations in rank-spread-code.md."""

from itertools import combinations
from unittest import TestCase

from snaperz import sweep


def lap(n):
    root = (n,) + (0,) * (n - 1)
    rows = [root]
    x = sweep(root)
    while x != root:
        rows.append(x)
        x = sweep(x)
    rows[1:] = rows[:0:-1]
    zero = bytes(len(rows))
    masks = [zero] + [
        bytes(bool(x[i - 1] and x[i]) for x in rows) for i in range(1, n)
    ] + [zero]
    return rows, masks, [w[:1] + w[:0:-1] for w in masks]


def first_starts(masks, j, k):
    seen = set()
    for t in range(len(masks[0]) - k + 1):
        key = masks[j][t:t+k], masks[j+1][t:t+k]
        if key not in seen:
            seen.add(key)
            yield t


def private_slots(n, j, k, q, readings):
    """Use nonoverlapping grid windows and the full displaced dictionaries."""
    _, masks, reflected = lap(n)
    fresh = set(first_starts(masks, j, k))
    size = q * (k + n + 1)
    width = 2 * size + n + 1
    step = (q + 4) * size
    starts = list(range(size, len(masks[0]) - step + size + 1, step))
    owner = {}
    for t in starts:
        for i in range(q):
            a = t + i * size
            for w in masks + reflected:
                for s in range(a - q, a + q + 1):
                    pattern = w[s:s+width]
                    if owner.setdefault(pattern, t) != t:
                        owner[pattern] = None

    selected = [reflected[-i] if i < 0 else masks[i] for i in readings]
    result = {}
    for t in starts:
        slots = []
        for i in range(q):
            a = t + i * size
            if slots and a < slots[-1] + width:
                continue
            if any(u in fresh for u in range(a, a + size)) and all(
                owner[w[a:a+width]] == t for w in selected
            ):
                slots.append(a)
        result[t] = slots
    return result


def distance(x, y):
    """Levenshtein distance, one row of the alignment table at a time."""
    row = list(range(len(y) + 1))
    for a in x:
        prev, row = row, [row[0] + 1]
        for j, b in enumerate(y):
            row.append(min(row[-1] + 1, prev[j+1] + 1, prev[j] + (a != b)))
    return row[-1]


class CommonWindows(TestCase):
    def test_strip_words(self):
        # Even with arbitrary starts, the data counted in (1)
        # specify the mask of every internal or exterior edge.
        repeats = 0
        for n in range(2, 18):
            rows, masks, reflected = lap(n)
            for h in {1, 3, n}:
                width = h + n + 1
                for l, r in combinations(range(n + 1), 2):
                    seen = {}
                    for t in range(len(rows) - width + 1):
                        row = rows[t]
                        data = (
                            sum(row[:l]), row[l:r],
                            masks[l][t:t+width], reflected[l][t:t+width],
                            masks[r][t:t+width],
                        )
                        out = tuple(w[t:t+h] for w in masks[l:r+1])
                        repeats += data in seen
                        self.assertEqual(seen.setdefault(data, out), out)
        self.assertGreater(repeats, 1000)

    def test_linear_distance(self):
        rows, masks, reflected = lap(29)
        starts = [59, 123, 452, 500, 948]
        width = 14 + 29 + 1
        self.assertLessEqual(starts[-1] + width, len(rows))
        self.assertTrue(set(starts).issubset(first_starts(masks, 22, 14)))
        self.assertTrue(all(x + width <= y for x, y in combinations(starts, 2)))
        self.assertEqual(min(
            distance(a[x:x+width], b[y:y+width])
            for x in starts for y in starts if x != y
            for a in masks[19:23] for b in masks + reflected
        ), 4)

    def test_two_private_slots(self):
        result = private_slots(31, 23, 22, 6, range(24, 30))
        self.assertEqual(len(result), 35)
        self.assertEqual(sum(bool(slots) for slots in result.values()), 27)
        self.assertEqual(sum(len(slots) >= 2 for slots in result.values()), 13)


"""Finite charge templates and independent packed-lap checks of the lag identities."""

from collections import defaultdict
from unittest import TestCase

from test_rank_block_mass import lap
from test_rank_charge_spectrum import charges

END = (450, 449, 450, 445, 450, 449, 450, 435, 450, 449, 450, 445, 450, 449, 450)
INNER = (12, 10, 10, 8, 8, 6, 6, 2, 4, 4, 2, 2, 2, 0, 0)


def section_clock(rows):
    starts = [t for t, x in enumerate(rows) if x[0] >= 17 and not any(x[1:17])]
    clock = [None] * len(rows)
    for t, s in zip(starts, starts[1:] + [len(rows)], strict=True):
        c = rows[s % len(rows)][0] - 16
        assert s - t == c + 466
        for v in range(t + 1, s + 1):
            clock[v % len(rows)] = (c, s - v)
    return starts, clock


def partitions(word, sizes):
    """Equality classes for all cyclic factors, using exact prefix doubling."""
    p = len(word)
    powers = [word]
    for b in range(1, max(sizes).bit_length()):
        old = powers[-1]
        labels = {}
        powers.append(
            [
                labels.setdefault((v, old[(i + 2 ** (b - 1)) % p]), len(labels))
                for i, v in enumerate(old)
            ]
        )
    result = {}
    for k in sizes:
        d = k.bit_length() - 1
        h = k - 2**d
        data = powers[d]
        classes = defaultdict(list)
        for i, v in enumerate(data):
            classes[v, data[(i + h) % p]].append(i)
        result[k] = set(map(tuple, classes.values()))
    return result


class ChargeHeadTests(TestCase):
    def test_templates(self):
        rows = lap(17)
        self.assertEqual(len(rows), 467)
        self.assertEqual(rows[451][:16], (1,) * 16)
        for i, u in enumerate(charges(rows)[1:16], 1):
            births = [t for t, x in enumerate(rows[:-1]) if not x[i] and rows[t + 1][i]]
            a, b = births[0], births[-1]
            self.assertEqual((a, b), (i - 1, END[i - 1]))
            self.assertLess(a, b)
            self.assertTrue(all(x[i] for x in rows[b + 1 : 452]))
            magnitude = 15 - 2 * (i // 2)
            self.assertEqual((u[a], u[b]), (-magnitude, magnitude))
            self.assertEqual(max(map(abs, u[a + 1 : b])), INNER[i - 1])
            self.assertLess(INNER[i - 1], magnitude)

    def test_lags(self):
        exemplar = charges(lap(17))
        for n in (17, 18, 19, 21, 24, 28):
            rows = lap(n)
            u = charges(rows)
            starts, clock = section_clock(rows)
            p = len(rows)
            for t, s in zip(starts, starts[1:] + [p], strict=True):
                c, d = clock[t][0], clock[s % p][0]
                self.assertEqual(u[16][t:s], [0] * 15 + [d - c] + [0] * (s - t - 16))
                for i in range(1, 16):
                    ref = exemplar[i].copy()
                    ref[i - 1] -= c - 1
                    ref[END[i - 1]] += d - 1
                    self.assertEqual(u[i][t:s], ref + [0] * (d - 1))
            for l, r in ((1, 1), (8, 8), (1, 7), (5, 11), (9, 15), (10, 16), (1, 16)):
                word = list(zip(*u[l : r + 1], strict=True))
                lag = min(END[l - 1 : r]) - r if r < 16 else -1
                ks = (1, 37, 469, 942) if r < 16 else (452, 469, 942)
                actual = partitions(word, [k + lag for k in ks])
                shifted = [clock[(t - r + 1) % p] for t in range(p)]
                for k, expected in partitions(shifted, ks).items():
                    self.assertEqual(actual[k + lag], expected, (n, l, r, k))

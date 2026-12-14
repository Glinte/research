"""Section coding tests for site 17 and the subsequent forced drain intervals."""

from unittest import TestCase

from snaperz import sweep
from test_rank_block_mass import lap
from test_rank_charge_head import section_clock
from test_rank_charge_spectrum import charges


def decode_charge(c, d, e, bits, following):
    """Use two adjacent masks and three excesses for the complete charge block."""
    mask = bits + (1,) * (d - 1) + (0,) * 32 + following + (1,) * (e - 1) + (0,)
    x = c
    u = [0] * (466 + d)
    for h in range(435 + d):
        if not mask[h] and x > 1:
            k = h + 1 if h < 435 else h + 32
            assert mask[k]
            end = k
            while end < len(mask) and mask[end]:
                end += 1
            u[h + 16] = end - k - (x - 1)
        if h < 435:
            x = 1 + x * mask[h]
    return u


def inverse(x):
    y = list(x)
    for j in reversed(range(1, len(y))):
        if y[j - 1] and y[j]:
            y[j - 1] += 1
            y[j] -= 1
        elif y[j - 1]:
            y[j - 1], y[j] = 1, y[j - 1] - 1
    return tuple(y)


def observation(x, r):
    return x[:r], int(x[r - 1] and x[r] > 0)


def replay(x, y, r):
    """Reconstruct prefix and collision mask, using just two truncated rows."""
    d = r - 17
    duration = 450 + y[0]
    width = max(r + 451, 2 * r - 1)
    left = x[:width]
    right = y[:width]
    out = []
    for _ in range(451):
        out.append(observation(left, r))
        left = inverse(left)
    for t in range(451, duration - 16 - d + 1):
        a = 1 + t - 451
        out.append(((a,) + (1,) * 15 + left[16:r], int(t < duration - 16 - d)))
    tail = []
    for _ in range(duration - len(out)):
        right = sweep(right)
        tail.append(observation(right, r))
    return out + tail[::-1]


class SectionTests(TestCase):
    def test_mask(self):
        for n in (18, 19, 21, 24, 26, 28, 31, 34, 36, 40):
            rows = lap(n)
            starts, _ = section_clock(rows)
            u = charges(rows)[17]
            bits = [int(x[16] and x[17] > 0) for x in rows]
            bits += bits
            sections = [tuple(bits[t + 16 : t + 451]) for t in starts]
            for j, t in enumerate(starts):
                s = starts[j + 1] if j + 1 < len(starts) else len(rows)
                c, d = rows[t][0] - 16, rows[s % len(rows)][0] - 16
                b = sections[j]
                self.assertEqual(b[0], sections[j - 1][-1])
                self.assertTrue(all(b[i] or b[i - 1] for i in range(1, 435)))
                if n % 2 == 0:
                    self.assertTrue(all(b[1::2]))
                self.assertEqual(
                    tuple(bits[t + 16 : s + 16]), b + (1,) * (d - 1) + (0,) * 32
                )
                self.assertEqual(bits[s - 17], 1)
                following = sections[(j + 1) % len(starts)]
                e = rows[starts[(j + 2) % len(starts)]][0] - 16
                self.assertEqual(decode_charge(c, d, e, b, following), u[t:s])

    def test_drain(self):
        for n in (18, 19, 22, 24, 28, 32, 38):
            rows = lap(n)
            starts, _ = section_clock(rows)
            for t, s in zip(starts, starts[1:] + [len(rows)], strict=True):
                for r in range(17, n):
                    self.assertEqual(
                        replay(rows[t], rows[s % len(rows)], r),
                        [observation(x, r) for x in rows[t:s]],
                    )

    def test_truncated_section(self):
        # The return to the root has the longest drain. Generate this one
        # interval backwards so the test is independent of the lap length.
        n = 1024
        rows = [(n,) + (0,) * (n - 1)]
        for _ in range(n + 450):
            rows.append(sweep(rows[-1]))
        rows.reverse()
        self.assertFalse(any(rows[0][1:17]))
        for r in (17, 18, 123, 480):
            self.assertEqual(
                replay(rows[0], rows[-1], r), [observation(x, r) for x in rows[:-1]]
            )

    def test_excess_ambiguity(self):
        rows = lap(40)
        starts, _ = section_clock(rows)
        u = charges(rows)[17]
        for j, expected in ((13, 12), (32, 6)):
            self.assertEqual(
                [rows[s][0] - 16 for s in starts[j - 4 : j + 6]],
                [2, 2, 4, 4, 2, 2, 4, 4, 2, 2],
            )
            self.assertEqual([rows[s][17] for s in starts[j - 1 : j + 3]], [1] * 4)
            self.assertEqual(u[starts[j] + 20], expected)

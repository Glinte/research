"""Exercise the two local schedule checks against independent scalar laps."""

import unittest
from unittest.mock import patch

from local_history_words import Words
from rank_product_alignment import AlignedVerify
from rank_product_windows import WindowProduct
from rank_visible import _Amounts, _Outgoing
from rank_window_visible import WindowVerify, WindowVisible
from snaperz import reference_count
from test_rank_visible import lap, setup
from test_support_product import repeat


class WindowVisibleTests(unittest.TestCase):
    def setUp(self):
        for name in ("gap_check", "last_check"):
            mock = patch.object(AlignedVerify, name, return_value=None)
            mock.start()
            self.addCleanup(mock.stop)

    def test_all_prefixes(self):
        copies = 0
        for n in (2, 5, 8, 9, 12):
            tails, tapes, counts, parity = lap(n, waits=True)
            _, verify, data = setup(n, tapes, WindowVerify)
            verify.scale = 128
            for i, state in enumerate(tails):
                answer = verify.prefix(data, i)
                self.assertEqual(
                    (answer.tails, answer.counts, answer.parity),
                    (state, counts[i], parity[i]),
                )
            counter = WindowVisible()
            self.assertEqual(counter.packed(n), reference_count(n))
            copies += counter.work.copied
        self.assertGreater(copies, 0)

    def test_gap_violation(self):
        w = Words()
        verify = WindowVerify(w, 8)
        verify.scale = 32
        ticks = w.build([0, 1, 1, 0, 0, 0, 1])
        drops = w.build([0, 0, 1, 0, 0, 0, 1])
        sends = w.build([1, 1])
        right = _Outgoing(ticks, drops, 0, 0, 0, 0, sends, 0)
        q = _Amounts(0, 0, 0, 0, w.build([(3, 1), (2, 1)]), 0)
        for hidden, ok in (([0, 0, 0], True), ([0, 1, 0], False), ([0, 0, 1], False)):
            self.assertIs(verify.gap_check(w.build(hidden), 0, right, q), ok)

    def test_schedules(self):
        # Recover both duration sequences without ever pairing them.
        n = 15
        tails, tapes, _, _ = lap(n, waits=True)
        w, verify, data = setup(n, tapes, WindowVerify)
        verify.scale = 256
        calls = []
        check = WindowProduct.certify

        def record(scan, a, b, d, c, forward, mirror):
            def keys(view):
                return [w.at(view[0], i)[0] for i in range(w.size[a])]

            calls.append((keys(forward), keys(mirror)))
            return check(scan, a, b, d, c, forward, mirror)

        with patch.object(WindowProduct, "certify", record):
            self.assertEqual(verify.prefix(data, len(tails) - 1).tails, tails[-1])
        expected = []
        for j in range(1, n):
            times = [s[j].x for s in tails]
            first, second = [], []
            previous = 0
            for i, x in enumerate(times[:-1]):
                if not x or times[i - 1]:
                    continue
                end = times.index(0, i)
                if x == 1 and (j + 1 == n or not tails[i][j + 1].x):
                    continue
                a = sum(not row[j - 1].x for row in tails[i:end])
                m, mirror = end - i, a + x
                first.append(((m, i - previous), mirror > 1))
                second.append(((mirror, i - previous), m > 1))
                previous = end
            if first:
                expected.extend([(first, second)] * 2)
        actual = [
            ([x[0] for x in left], [x[0] for x in right]) for left, right in calls
        ]
        self.assertEqual(actual, expected)
        self.assertTrue(any(x != y for x, y in expected))

    def test_long_copy(self):
        n = 5
        tails, tapes, _, _ = lap(n, waits=True)
        w, verify, data = setup(n, tapes, WindowVerify)
        copies = 1 << 12
        verify.scale = 512
        offered = {k: repeat(w, word, copies) for k, word in data.items()}
        ticks = (len(tails) - 1) * copies - 2
        self.assertIsNone(verify.prefix(offered, ticks))
        answer = verify.prefix(offered, ticks, unique=False)
        self.assertEqual(answer.tails, tails[-3])

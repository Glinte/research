"""Verify the nested-power check with the actual collision-clock decoder."""

from unittest import TestCase
from unittest.mock import patch

from local_history_words import Words
from rank_power_clock import PowerClock
from rank_relation import Relation
from snaperz import reference_count
from test_rank_mask_clock import lap
from test_support_product import repeat


class PowerClockTests(TestCase):
    def test_from_width(self):
        for n in [*range(1, 13), 15, 19]:
            c = PowerClock()
            self.assertEqual(c.packed(n), reference_count(n))
        self.assertGreater(c.work.longest, 64)

    def test_force_nested(self):
        for n in (2, 3, 4, 5):
            w = Words()
            rows, streams, parity = lap(n)
            verify = PowerClock(1, 2 * (len(rows)-1) * (n+2)).verifier(w, n)
            verify.scale = 2 * (len(rows)-1) * verify.modulus
            data = {k: repeat(w, w.build(xs), 1 << 29) for k, xs in streams.items()}
            t = w.size[data[0, 0]] - 1
            with patch.object(Relation, "arithmetic", return_value=None):
                frame = verify.prefix(data, t, unique=False)
                self.assertEqual(tuple(site.x for site in frame.tails), rows[-2])
                self.assertEqual(frame.parity, parity[-1] ^ parity[-2])
                self.assertIsNone(verify.prefix(data, t))
                x = data[1, 0]
                data[1, 0] = w.join(w.slice(x, 0, t-1), w.letter(1-w.at(x, t-1)))
                self.assertIsNone(verify.prefix(data, t, unique=False))

    def test_corrupt_middle(self):
        n = 6
        w = Words()
        verify = PowerClock().verifier(w, n)
        _, streams, _ = lap(n)
        data = {k: repeat(w, w.build(xs), 128) for k, xs in streams.items()}
        t = w.size[data[0, 0]]
        verify.scale = 6
        with patch.object(Relation, "arithmetic", return_value=None):
            self.assertIsNotNone(verify.prefix(data, t, unique=False))
            k, i = (4, 1), t//2 + 5
            x = data[k]
            data[k] = w.join(w.slice(x, 0, i), w.join(
                w.letter(1-w.at(x, i)), w.slice(x, i+1, t)
            ))
            self.assertIsNone(verify.prefix(data, t, unique=False))

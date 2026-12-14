from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from facilitated_sweep import idle_count
from gap_peaks import Peaks, encode
from gap_walks import extrema, walks
from local_history_words import Words


class PeakIndexTest(TestCase):
    def test_examples(self):
        self.assertEqual(encode(1), [])
        self.assertEqual(encode(4), ["SS", "RRTS", "RRRSR"])
        for n in range(1, 21):
            table = Peaks.from_strings(encode(n))
            self.assertEqual(table.stats(), idle_count(n))
            y = walks(n)
            for i, row in enumerate(y, 1):
                peaks = extrema(row)
                self.assertEqual(len(peaks), table.length[i-1])
                for k, point in enumerate(peaks):
                    self.assertEqual(table.peak(i, k), point)
            x = (n,)+(0,)*(n-1)
            for t in range(table.period):
                if n < 15 or t % 41 == 0:
                    self.assertEqual(table.row(t), x)
                x = inverse_sweep(x)

    def test_grammar(self):
        n = 11
        w = Words()
        streams = [w.build(word) for word in encode(n)]
        for _ in range(71):
            streams = [w.join(s, s) for s in streams]
        table = Peaks(w, streams)
        size = len(w.size)
        p = idle_count(n)["period"]
        self.assertEqual(table.period, p << 71)
        x = (n,)+(0,)*(n-1)
        for t in range(p):
            self.assertEqual(table.row(t-p), x)
            self.assertEqual(table.row(t+(p << 68)), x)
            x = inverse_sweep(x)
        self.assertEqual(len(w.size), size)

    def test_errors(self):
        for words in [[""], ["Sx"], ["T"], ["SS", "R"]]:
            with self.assertRaises(ValueError):
                Peaks.from_strings(words)
        table = Peaks.from_strings(encode(3))
        with self.assertRaises(IndexError):
            table.peak(2, 4)
        with self.assertRaises(IndexError):
            table.mass(4, 17)
        with self.assertRaises(ValueError):
            encode(-1)

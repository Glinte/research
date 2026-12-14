"""Compare the two marker reconstructions with direct physical runs."""

import unittest

from carry_return_peak_marks import from_initial, from_tails, peak_runs, project
from gap_peaks import encode
from local_history_words import Words
from support_pairs import RunTail, pairs, step


def lap(n):
    root = (n,)+(0,)*(n-1)
    state = tuple(RunTail(x, 0, 0) for x in root)
    columns = [[] for _ in root]
    marked = [[] for _ in root]
    while True:
        for column, pair in zip(columns, pairs(tuple(t.x for t in state))):
            column.append(pair)
        state, records = step(state)
        for i in range(1, n):
            if (i, 2) in records:
                marked[i].append(records[i, 2])
        if tuple(t.x for t in state) == root:
            return columns, marked


class PeakMarks(unittest.TestCase):
    def compare(self, n, doublings=0):
        w = Words()

        def copies(data):
            word = w.build(data)
            for _ in range(doublings):
                word = w.join(word, word)
            return word

        columns, marks = lap(n)
        for i, peaks in enumerate(encode(n), 1):
            left, right = copies(columns[i-1]), copies(columns[i])
            records = peak_runs(w, copies(peaks))
            initial = project(w, records, lambda x: x[:2])
            tails = project(w, records, lambda x: x[2])
            expected = copies(marks[i])
            self.assertTrue(w.equal(from_initial(w, left, right, initial), expected))
            self.assertTrue(w.equal(from_tails(w, left, right, tails), expected))

    def test_packed(self):
        for n in range(2, 20):
            with self.subTest(n=n):
                self.compare(n)

    def test_doubled(self):
        self.compare(7, 24)

    def test_wrong_tail(self):
        w = Words()
        columns, _ = lap(8)
        left, right = map(w.build, columns[:2])
        records = peak_runs(w, w.build(encode(8)[0]))
        wrong = project(w, records, lambda x: x[2]+1)
        with self.assertRaises(ValueError):
            from_tails(w, left, right, wrong)


if __name__ == '__main__':
    unittest.main()

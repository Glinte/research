import unittest
from collections import Counter
from itertools import accumulate

from controlled_peak import positions
from cut_time_cover import Block, EMPTY, Word, summarize
from cut_time_pair_path import Boundary
from cut_time_threshold import position, sweep
from test_cut_time_native import native


def erodible_cycles(n):
    seen = set()
    for x in native(n):
        if x in seen:
            continue
        rows = []
        y = x
        contacts = set()
        while True:
            rows.append(y)
            seen.add(y)
            contacts.update(i for i, s in enumerate(accumulate(y), 1) if i == s)
            y = sweep(y)
            if y == x:
                break
        if len(contacts) == n:
            yield rows


def releases(rows):
    n = len(rows[0])
    sites = [positions(x)[n-3] for x in rows]*2
    starts = [i for i, x in enumerate(rows) if Boundary.read(x, n-2)]
    out = EMPTY
    for i, j in zip(starts, starts[1:]+[starts[0]+len(rows)]):
        h = max(sites[i:j])
        d, e = h-sites[i], h-sites[j]
        out = out.then(Word.run(Block(h, d, (j-i-d-e-2)//2, e)))
    return out


def meets_section(rows):
    for x in rows:
        i = position(x)
        if i >= 2 and x[i-2] >= 3 and x[i-1:i+1] == (1, 1):
            return True
    return False


def canonical(word):
    w = tuple((b.peak, b.left, b.half, b.right) for b in word)
    return min(w[i:]+w[:i] for i in range(len(w)))


class CoverTests(unittest.TestCase):
    def test_all_cycles(self):
        predicted = Counter()
        for n in range(4, 17, 2):
            actual = Counter()
            following = Counter()
            for rows in erodible_cycles(n):
                word = releases(rows)
                if n > 4 and not meets_section(rows):
                    actual[canonical(word)] += 1
                for factor, output in summarize(word).covers():
                    self.assertEqual(output.ticks, factor*len(rows))
                    following[canonical(output)] += 1
            self.assertEqual(actual, predicted)
            predicted = following

    def test_double(self):
        word = Word.run(Block(7, 7, 8, 7))
        (factor, lifted), = summarize(word).covers()
        self.assertEqual((factor, lifted.ticks, lifted.length), (2, 64, 6))

    def test_formal_power(self):
        # A local rule test only. The physical profile is excluded at the left.
        copies = 10**150+3
        word = Word.run(Block(9, 1, 3, 1), copies)
        (factor, lifted), = summarize(word).covers()
        self.assertEqual((factor, lifted.ticks, lifted.length), (1, 10*copies, copies))
        self.assertEqual(summarize(lifted).peak, 11)


if __name__ == "__main__":
    unittest.main()

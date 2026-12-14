"""Split excursion words from one-site observations and rank motions."""

import unittest

import snaperz
from rank_history import (BLANK, D, F, J, NESTED, OUTER, U, VISIT, RankHistories,
                          Verify, Visit, Words, split_letters, sweep)
from test_rank_history import particles, trace


def local(n, q, total, x, right, y, next_right):
    """Use one site's occupancies, right supports and carried prefix mass."""
    later = total + y*(1-next_right) - (y > 0)
    out = {}
    for i in range(total-x, total):
        move = U if i < later-y else D if i >= later else J if i > later-y else F
        gap = 0 if i+1 == n or i+1 < total else 2-right
        out[i, q] = Visit(move, gap, 0)
        if move == U and gap:
            out[i, q, "duration"] = OUTER if gap == 1 else NESTED
    if not x and 0 < total < n:
        out[total-1, q, "duration"] = VISIT

    if not right and 0 < total < n:
        out[total-1, q+1, "arc"] = VISIT if x else BLANK
    if total < later < n:
        out[later-1, q+1, "arc"] = NESTED
    return out, later


def projected(n, steps):
    """Split an independent trace of the original four-letter clock."""
    path, records = trace(n, steps, "blanks")
    for key, word in list(records.items()):
        if len(key) == 3:
            records[key] = [NESTED if x == OUTER else x for x in word]
            records[key[:2]+("duration",)] = [VISIT if x == BLANK else x for x in word]
    return path, records


class FactorTests(unittest.TestCase):
    def test_from_one_site(self):
        for n in range(1, 10):
            for row in snaperz.states(n):
                after = snaperz.sweep(row)
                seen = {}
                for q in range(n):
                    right = bool(q+1 < n and row[q+1])
                    following = bool(q+1 < n and after[q+1])
                    emitted, later = local(n, q, sum(row[:q+1]),
                                           row[q], right, after[q], following)
                    self.assertEqual(later, sum(after[:q+1]))
                    self.assertTrue(seen.keys().isdisjoint(emitted))
                    seen.update(emitted)
                self.assertEqual(seen, split_letters(sweep(particles(row))[1]), row)

    def test_prefixes_and_corruptions(self):
        n, steps = 16, 286
        path, records = projected(n, steps)
        w = Words()
        verify = Verify(w, gaps="split")
        offers = {key: w.build(s) for key, s in records.items()}
        for t, target in enumerate(path):
            self.assertEqual(verify.prefix(n, offers, t).positions, target)
        seen = set()
        for key, word in records.items():
            if len(key) != 3:
                continue
            short = w.build(word[:-1])
            self.assertIsNone(verify.prefix(n, {**offers, key: short}, steps))
            for index in {0, len(word)//2, len(word)-1}:
                seen.add((key[-1], word[index]))
                for c in (OUTER, NESTED, VISIT, BLANK):
                    if c != word[index]:
                        bad = w.build([*word[:index], c, *word[index+1:]])
                        self.assertIsNone(verify.prefix(n, {**offers, key: bad}, steps),
                                          (key, index, c))
        self.assertEqual(seen, {("duration", OUTER), ("duration", NESTED),
                                ("duration", VISIT), ("arc", NESTED),
                                ("arc", VISIT), ("arc", BLANK)})

    def test_long_grammar(self):
        n = 8
        period = snaperz.reference_count(n)["period"]
        path, records = projected(n, period)
        w = Words()
        verify = Verify(w, gaps="split")
        offers = {key: w.build(s) for key, s in records.items()}
        for _ in range(41):
            offers = {key: w.join(x, x) for key, x in offers.items()}
        for skip in (0, 1, 7):
            frame = verify.prefix(n, offers, (period << 41)-skip, False)
            self.assertEqual(frame.positions, path[-1-skip])
        self.assertIsNone(verify.prefix(n, offers, period << 41))

    def test_discovery(self):
        for n in (1, 2, 5, 11, 14, 16):
            expected = snaperz.reference_count(n)
            h = RankHistories()
            self.assertEqual(h.packed(n, gaps="split"), expected)
            _, truth = projected(n, expected["period"]-1)
            self.assertEqual(h.histories.keys(), truth.keys())
            for key, word in truth.items():
                self.assertTrue(h.words.equal(h.histories[key].data, h.words.build(word)))
        self.assertGreater(h.work.longest, 1)


if __name__ == "__main__":
    unittest.main()

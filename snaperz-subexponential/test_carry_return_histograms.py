"""Recode the original per-node active histories without access to any neighbor."""

import unittest
from collections import Counter

from carry_return_histograms import Histograms, Verify
from carry_return_stars import HOLD, Part
from carry_return_stills import MARK, Move, Rung, Shape
from local_history_words import Words
from rank_history import D, J, U
from snaperz import reference_count
from test_carry_return_stars import trace as active_trace


def regroup(chunk):
    """Combine the old one-tick groups from the J letters through a movement."""
    first, last, totals = {}, {}, {}
    for c in chunk:
        for v, part in c.block:
            first.setdefault(v, part)
            last[v] = part.last
            totals.setdefault(v, Counter()).update(dict(part.counts))
    out, right = [], None
    for v, counts in sorted(totals.items()):
        p = first[v]
        a, b = p.first, last[v]
        if not chunk[0].idle and counts[HOLD] >= 2:
            delta = counts.pop(HOLD)-(len(chunk)-1)
            right = v, delta
            mark = MARK+delta
            counts[mark] = 1
            if a == HOLD:
                a = mark
            if b == HOLD:
                b = mark
        out.append((v, Part(p.kind, a, b, tuple(sorted(counts.items())))))
    return tuple(out), right


def recode(i, v, seq):
    """A literal version of the single-word grammar transformation."""
    records = {}
    prior_up = v[0] < i and all(x == v[0] for x in v)
    hist = None
    start = 0
    for j, c in enumerate(seq):
        if c.move == J:
            continue
        chunk = seq[start:j+1]
        run = j-start
        start = j+1
        tag = -min(3, run)
        if i > 1 and run >= 2 and not chunk[1].first:
            tag = -tag
        block, right = regroup(chunk)
        first = chunk[0].first
        letter = Move(c.move, c.right, c.after, chunk[0].delay, c.branch,
                      chunk[0].idle, first, block, tag)
        records.setdefault(0, []).append(letter)
        if i > 1 and (run or c.move == D) and first:
            if hist is not None:
                records.setdefault(-1, []).append(tuple(hist))
            hist = []
        left = int(prior_up)-int(c.move == D) if tag <= -2 else None
        for q in range(1, run+1):
            begins = q >= 2 and tag > 0 and len(hist) < q
            r = Rung(Shape(tag, left, right), q < run, begins)
            records.setdefault(q, []).append(r)
            if i > 1 and tag >= -1:
                if len(hist) < q:
                    hist.append(0)
                hist[q-1] += 1
        prior_up = c.move == U
    return records


def trace(n, samples, laps=1):
    path, data = active_trace(n, samples, laps)
    result = {(i, v, q): text for (i, v), seq in data.items()
              for q, text in recode(i, v, seq).items()}
    return path, result


class Tests(unittest.TestCase):
    def test_prefixes(self):
        for n in range(2, 14):
            for samples in ((), range(n), range(0, n, 3)):
                path, data = trace(n, samples)
                w = Words()
                check = Verify(w, samples)
                offers = {key: w.build(seq) for key, seq in data.items()}
                for t in (0, 1, len(path)//2, len(path)-2, len(path)-1):
                    result = check.prefix(n, offers, t, exclude_return=False)
                    self.assertIsNotNone(result, (n, t, samples))
                    self.assertEqual(result.positions, path[t])
                self.assertIsNone(check.prefix(n, offers, len(path)-1))

    def test_discovery(self):
        copies = 0
        self.assertEqual(Histograms().packed(1), reference_count(1))
        for n in range(2, 14):
            for samples in ((), range(0, n, 3)):
                table = Histograms()
                self.assertEqual(table.packed(n, samples), reference_count(n))
                copies += table.work.copied
                w = table.words
                path, data = trace(n, samples)
                full = {k: w.build(seq) for k, seq in data.items()}
                used = table.verify.prefix(n, full, len(path)-2).counts
                self.assertEqual(used.keys(), table.histories.keys())
                for k, h in table.histories.items():
                    self.assertTrue(w.equal(h.data, w.slice(full[k], 0, used[k])), (n, samples, k))
        self.assertGreater(copies, 0)

    def test_bad_histories(self):
        n = 13
        path, data = trace(n, ())
        w = Words()
        check = Verify(w, ())
        offers = {key: w.build(seq) for key, seq in data.items()}
        cases = {}
        for key, seq in data.items():
            for j, c in enumerate(seq):
                if key[2] == -1:
                    if not c:
                        cases["empty"] = key, j, (1,)
                    if len(c) >= 3:
                        cases["count"] = key, j, c[:-1]
                        cases["padding"] = key, j, c+(0,)
                elif not key[2] and c.tag == -1:
                    cases["singleton"] = key, j, c._replace(tag=1)
                elif key[2] >= 2 and c.shape.tag >= 2:
                    cases[c.first] = key, j, c._replace(first=not c.first)
        self.assertEqual(len(cases), 6)
        for key, j, replacement in cases.values():
            seq = data[key]
            bad = {**offers, key: w.build(seq[:j]+[replacement]+seq[j+1:])}
            self.assertIsNone(check.prefix(n, bad, len(path)-1, False), (key, j, replacement))

    def test_long_grammar(self):
        n = 5
        w = Words()
        check = Verify(w, ())
        path, first = trace(n, ())
        _, both = trace(n, (), laps=2)
        repeated = {k: w.build(seq[len(first.get(k, ())):]) for k, seq in both.items()}
        for _ in range(22):
            repeated = {k: w.join(x, x) for k, x in repeated.items()}
        offers = {k: w.join(w.build(first.get(k, ())), x) for k, x in repeated.items()}
        t = (len(path)-1)*((1 << 22)+1)-2
        self.assertEqual(check.prefix(n, offers, t, False).positions, path[-3])

"""Cross-check visible episode tapes independently from ordinary packed sweeps."""

import unittest
from itertools import pairwise
from unittest.mock import patch

from local_history_words import Words
from rank_visible import FluxVerify, FluxVisible, Site, Verify, Visible, _pair
from snaperz import reference_count, sweep
from test_support_product import repeat


def lap(n, *, waits=False):
    root = (n,)+(0,)*(n-1)
    rows = [root]
    while (row := sweep(rows[-1])) != root:
        rows.append(row)
    rows = [root, *rows[:0:-1], root]
    tails = [tuple(Site(x) for x in root)]
    tapes = {(j, k): [] for j in range(n) for k in range(4)}
    counts, parity = [dict.fromkeys(tapes, 0)], [0]
    for t, (x, y) in enumerate(pairwise(rows)):
        states = [Site(y[0])]
        tapes[0, 0].append((1, 1, 0, 0))
        for j in range(1, n):
            s, nxt = int(x[j] > 0), int(y[j] > 0)
            big = int(not s and y[j] > 1 and (not waits or y[j-1] > 0))
            tapes[j, 0].append((s, nxt, int(s and x[j-1] > 0), big))
            if not s and nxt:
                tapes[j, 1].append(y[j])
            start = t
            while rows[start][j]:
                start -= 1
            episode = rows[start+1:t+1]
            h = rows[start+1][j]
            absence = sum(v[j-1] == 0 for v in episode)
            discharges = [v for v in episode if j+1 == n or not v[j+1]]
            waiting = 0
            if s:
                # Read silence independently from the whole episode's flux.
                if waits:
                    end = t+1
                    while rows[end][j]:
                        end += 1
                    waiting = int(all(row[j] == 1 and (j+1 == n or not row[j+1])
                                      for row in rows[start+1:end]))
                    tapes[j, 0][-1] = (s, nxt, int(x[j-1] > 0), waiting)
                    visible = 1-waiting
                else:
                    visible = int(len(episode) > 1 or nxt or h > 1)
                if visible and (j+1 == n or not x[j+1]):
                    tapes[j, 2].append((x[j]-1, int(len(discharges) == 1), 1-nxt))
                if not nxt:
                    tapes[j, 3].append((absence, h, visible))
            paid = int(bool(discharges) and not waiting)
            states.append(Site(y[j], h, len(episode), absence, paid, waiting)
                          if nxt else Site(0))
        tails.append(tuple(states))
        parity.append(parity[-1] ^ x[-1])
        counts.append({k: len(v) for k, v in tapes.items()})
    return tails, tapes, counts, parity


def setup(n, tapes, verifier=Verify):
    w = Words()
    verify = verifier(w, n)
    while verify.scale < 16:
        verify.refine()
    return w, verify, {k: w.build(v) for k, v in tapes.items()}


def variations(k, value):
    if k == 1:
        yield value+1 if value == 1 else value-1
        return
    for i, current in enumerate(value):
        if k == 0 or (k == 2 and i) or (k == 3 and i == 2):
            new = 1-current
        else:
            new = current+1
        yield (*value[:i], new, *value[i+1:])


class VisibleTests(unittest.TestCase):
    widths = range(2, 15, 2)
    counter = Visible
    waits = False

    def test_multiple_gap_fallback(self):
        for n in (8, 14):
            tails, tapes, _, _ = lap(n)
            w, verify, data = setup(n, tapes)
            verify.scale = 512
            verify.gaps.certify = lambda *args: None
            for t, state in enumerate(tails[:-1]):
                self.assertEqual(verify.prefix(data, t).tails, state, (n, t))

            expected = []
            for j in range(1, n):
                visible = [i for i, (_, _, v) in enumerate(tapes[j, 3]) if v]
                drops = [(1-fresh, int(q > 0)) for q, fresh, end in tapes[j, 2] if end]
                if len(drops) < 2:
                    continue
                keep = [i for i, (a, b) in enumerate(pairwise(drops)) if a[0] and b[0]]
                expected.append(([int(visible[i+1] > visible[i]+1) for i in keep],
                                 [drops[i][1] for i in keep]))
            with patch.object(verify.multiple_gaps, "certify",
                              wraps=verify.multiple_gaps.certify) as scan:
                self.assertEqual(verify.prefix(data, len(tails)-1).tails, tails[-1])
            self.assertEqual(len(scan.call_args_list), len(expected))
            for call, (hidden, sends) in zip(scan.call_args_list, expected):
                h, t = call.args
                self.assertTrue(w.equal(h, w.build(hidden)))
                self.assertTrue(w.equal(t, w.build(sends)))
            self.assertTrue(any(any(h) for h, _ in expected))
            self.assertTrue(any(any(t) for _, t in expected))

    def test_multiple_gap_conflicts(self):
        tails, tapes, counts, _ = lap(14)
        w, verify, data = setup(14, tapes)
        verify.scale = 512
        verify.gaps.certify = lambda *args: None
        check = verify.gap_check

        def inject(gaps, tape, right, q):
            size = w.size[right.sends]
            for i in range(size):
                if not w.at(right.sends, i):
                    continue
                where = (w.at(q.last, i) >= 0, w.at(q.last, i+1) >= 0) if i+1 < size else None
                if where == target:
                    prefix = w.join(w.slice(gaps, 0, i+1), w.letter(1))
                    gaps = w.join(prefix, w.slice(gaps, i+2, size+1))
                    break
            return check(gaps, tape, right, q)

        verify.gap_check = inject
        for target in ((False, False), (False, True), (True, False), (True, True)):
            self.assertIsNone(verify.prefix(data, len(tails)-1), target)
        target = None
        first = next(t for t, c in enumerate(counts) if any(
            k == 2 and length and tape[length-1][0] and tape[length-1][2]
            for (j, k), tape in tapes.items() if (length := c[j, k])))
        self.assertIsNone(verify.prefix(data, first))

    def test_prefixes(self):
        for n in self.widths:
            tails, tapes, counts, parity = lap(n, waits=self.waits)
            w, verify, data = setup(n, tapes, self.counter.verifier)
            for t, state in enumerate(tails):
                if t:
                    emitted = {k: tape[counts[t][k]-1] for k, tape in tapes.items()
                               if counts[t][k] > counts[t-1][k]}
                    self.assertEqual(self.counter.advance(tails[t-1]), (state, emitted), (n, t))
                exact = {k: w.slice(v, 0, counts[t][k]) for k, v in data.items()}
                for offer in (exact, data):
                    frame = verify.prefix(offer, t)
                    self.assertIsNotNone(frame, (n, t))
                    self.assertEqual(frame.tails, state)
                    self.assertEqual(frame.counts, counts[t])
                    self.assertEqual(frame.parity, parity[t])
            self.assertIsNone(verify.prefix(data, len(tails)))

    def test_corruption(self):
        n = 9 if self.waits else 8
        tails, tapes, counts, _ = lap(n, waits=self.waits)
        w, verify, data = setup(n, tapes, self.counter.verifier)
        for key, tape in tapes.items():
            for i, record in enumerate(tape):
                consumed = next(t for t, c in enumerate(counts) if c[key] > i)
                for changed in variations(key[1], record):
                    altered = tape.copy()
                    altered[i] = changed
                    bad = {**data, key: w.build(altered)}
                    for t in (consumed, len(tails)-1):
                        self.assertIsNone(verify.prefix(bad, t), (key, i, t, changed))
                short = {**data, key: w.slice(data[key], 0, i)}
                self.assertIsNone(verify.prefix(short, consumed), (key, i))

    def test_last_discharge_fallbacks(self):
        tails, tapes, _, _ = lap(14)
        _, verify, data = setup(14, tapes)
        verify.scale = 512
        verify.last.certify = lambda *args: None
        self.assertEqual(verify.prefix(data, len(tails)-1).tails, tails[-1])

        # Force the b,I attempt to run out of rounds. Use a,I instead.
        calls = []

        def only_second_attempt(w, a, b, limit):
            calls.append(a)
            return _pair(w, a, b, limit) if len(calls) % 2 == 0 else None

        with patch("rank_visible._pair", only_second_attempt):
            for t in (58, 59, len(tails)-1):
                self.assertEqual(verify.prefix(data, t).tails, tails[t])
        self.assertEqual(len(calls), 6*13)

    def test_centered_fallback(self):
        tails, tapes, _, _ = lap(14)
        w, verify, data = setup(14, tapes)
        verify.last.certify = lambda *args: None
        with patch("rank_visible._pair", return_value=None):
            for t in (58, 59):
                self.assertEqual(verify.prefix(data, t).tails, tails[t])
            with patch.object(verify.centered, "certify", wraps=verify.centered.certify) as scan:
                self.assertEqual(verify.prefix(data, len(tails)-1).tails, tails[-1])
        self.assertEqual(len(scan.call_args_list), 13)
        for call in scan.call_args_list:
            a, runs, amounts = call.args
            k = w.size[a]
            for i in range(k):
                self.assertEqual(w.at(a, i), w.at(a, k-1-i))
                self.assertEqual(w.at(runs, i), w.at(amounts, k-1-i))

    def test_centered_large_absence(self):
        w = Words()
        verify = Verify(w, 8)
        count = 1 << 40
        interior = repeat(w, w.letter((2, 0)), count)

        def block(first, final):
            body = w.join(w.letter((first, 0)), interior)
            return w.join(body, w.letter((final, 1)))

        # h=b=2, both end C runs of length two, unit interior transfers.
        elapsed = block(3, 0)
        a = w.letter(4+2*count)
        self.assertTrue(verify.centered_check(elapsed, block(4, 2), a))
        # Shift one unit from the first transfer to the last. Labels,
        # interiors and the whole reflected sum stay the same.
        self.assertFalse(verify.centered_check(elapsed, block(3, 3), a))

    def test_product_fallbacks(self):
        tails, tapes, _, _ = lap(14)
        _, verify, data = setup(14, tapes)
        verify.last.certify = verify.centered.certify = lambda *args: None
        check = verify.product.certify
        calls = []

        def second_only(*args):
            calls.append(args)
            return check(*args) if len(calls) % 2 == 0 else None

        with patch("rank_visible._pair", return_value=None):
            for attempt in (check, second_only):
                verify.product.certify = attempt
                for t in (58, 59, len(tails)-1):
                    self.assertEqual(verify.prefix(data, t).tails, tails[t])
        self.assertEqual(len(calls), 6*13)

    def test_paired_grammar(self):
        w = Words()
        word = [1, 2, 2, 1, 0, 0, 0]
        flags = [0, 1, 1, 0, 1, 0, 1]
        copies = 1 << 32
        a, b, target = (repeat(w, w.build(xs), copies)
                        for xs in (word, flags, list(zip(word, flags, strict=True))))
        self.assertIsNone(_pair(w, a, b, 2))
        self.assertTrue(w.equal(_pair(w, a, b, 4096), target))

    def test_compressed_repetitions(self):
        n = 9 if self.waits else 8
        tails, tapes, counts, parity = lap(n, waits=self.waits)
        p, copies = len(tails)-1, 1 << 35
        w, verify, words = setup(n, tapes, self.counter.verifier)
        while verify.scale < p:
            verify.refine()
        data = {k: repeat(w, word, copies) for k, word in words.items()}
        ticks = copies*p-3
        self.assertIsNone(verify.prefix(data, ticks))
        frame = verify.prefix(data, ticks, unique=False)
        self.assertEqual(frame.tails, tails[-4])
        self.assertEqual(frame.parity, parity[-1] ^ parity[-4])
        for key in data:
            end = (copies-1)*counts[-1][key]+counts[-4][key]
            self.assertEqual(frame.counts[key], end)
        for key in ((3, 0), (3, 1), (3, 2), (3, 3)):
            end, node = frame.counts[key], data[key]
            changed = next(variations(key[1], w.at(node, end-1)))
            altered = w.join(w.slice(node, 0, end-1), w.letter(changed))
            self.assertIsNone(verify.prefix({**data, key: altered}, ticks, unique=False), key)
        verify.scale = 4096
        verify.gaps.certify = lambda *args: None
        self.assertEqual(verify.prefix(data, ticks, unique=False), frame)

    def test_discovery(self):
        for n in self.widths:
            counter = self.counter()
            self.assertEqual(counter.packed(n), reference_count(n))
            _, tapes, _, _ = lap(n, waits=self.waits)
            w = counter.words
            for key, tape in tapes.items():
                self.assertTrue(w.equal(counter.histories[key].data, w.build(tape)), (n, key))
        self.assertGreater(counter.work.copied, 0)

    def test_width(self):
        for n in (1, 3, 5, 13):
            with self.assertRaises(ValueError):
                Visible().packed(n)
            with self.assertRaises(ValueError):
                Verify(Words(), n)


class FluxTests(unittest.TestCase):
    widths = range(1, 16)
    counter = FluxVisible
    waits = True
    test_prefixes = VisibleTests.test_prefixes
    test_corruption = VisibleTests.test_corruption
    test_discovery = VisibleTests.test_discovery
    test_compressed_repetitions = VisibleTests.test_compressed_repetitions

    def test_width_21_copy(self):
        """Replay the example in counting-results.md using only earlier pieces."""
        tails, tapes, counts, parity = lap(21, waits=True)
        rows = [tuple(site.x for site in row) for row in tails[:-1]]
        self.assertEqual(len(set(rows)), len(rows))
        for i in range(172):
            self.assertEqual(rows[1680+i], rows[744+i][:16] + rows[280+i][16:])
        self.assertNotEqual(rows[1852], rows[916][:16] + rows[452][16:])

        # The scalar lap finds witnesses for each tape independently.
        # The verifier gets only the prefix and slices of that prefix.
        w = Words()
        verify = FluxVerify(w, 21)
        while verify.scale < 16:
            verify.refine()
        data = {}
        for key, tape in tapes.items():
            end = counts[1680][key]
            part = tape[end:counts[1753][key]]
            prefix = w.build(tape[:end])
            data[key] = prefix
            if part:
                start = next(i for i in range(end-len(part)+1) if tape[i:i+len(part)] == part)
                data[key] = w.join(prefix, w.slice(prefix, start, start+len(part)))
        frame = verify.prefix(data, 1753)
        self.assertEqual(frame.tails, tails[1753])
        self.assertEqual(frame.parity, parity[1753])
        self.assertEqual(frame.counts, counts[1753])

    def test_waiting_gap_fallback(self):
        tails, tapes, _, _ = lap(15, waits=True)
        _, verify, data = setup(15, tapes, FluxVerify)
        verify.scale = 512
        verify.gaps.certify = lambda *args: None
        self.assertTrue(any(t.waiting and t.age > 1 for row in tails for t in row))
        for i, state in enumerate(tails):
            self.assertEqual(verify.prefix(data, i).tails, state, i)

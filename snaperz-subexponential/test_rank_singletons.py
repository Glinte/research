"""Check singleton tapes against the packed rows used by the positive counter."""

import unittest
from itertools import combinations

from local_history_words import Words
from rank_disjoint import Disjoint
from rank_positive import Site
from rank_singletons import Singletons, Verify, step
from snaperz import reference_count
from test_rank_positive import lap as positive_lap
from test_rank_positive import mutations
from test_support_product import repeat


def lap(n):
    """Derive right births from successive piles, retaining the original H tapes."""
    tails, old, counts, parity = positive_lap(n)
    tapes = {(i, 2): old[i, 2] for i in range(n)}
    for i in range(n):
        x, y = [], []
        for t, (s, nxt, hit, selected, _, _) in enumerate(old[i, 0]):
            u = int(i+1 < n and tails[t][i+1].x > 0)
            v = int(i+1 < n and tails[t+1][i+1].x > 0)
            birth = int(not u and v)
            x.append((s, nxt, hit, selected, 0 if selected else birth))
            y.append((selected, selected*hit, s*u, selected*birth))
        tapes[i, 0], tapes[i, 1] = x, y
    return tails, tapes, counts, parity


def verifier(n, tapes, scale=8):
    w = Words()
    verify = Verify(w, n)
    verify.scan = Disjoint(w, scale)
    return w, verify, {key: w.build(tape) for key, tape in tapes.items()}


class SingletonTests(unittest.TestCase):
    def test_prefixes(self):
        for n in range(2, 15, 2):
            tails, tapes, counts, parity = lap(n)
            w, verify, data = verifier(n, tapes)
            for t, state in enumerate(tails):
                if t:
                    emitted = {k: tape[counts[t][k]-1] for k, tape in tapes.items()
                               if counts[t][k] > counts[t-1][k]}
                    self.assertEqual(step(tails[t-1]), (state, emitted), (n, t))
                exact = {k: w.slice(v, 0, counts[t][k]) for k, v in data.items()}
                for offer in (exact, data):
                    frame = verify.prefix(offer, t)
                    self.assertIsNotNone(frame, (n, t))
                    self.assertEqual(frame.tails, state)
                    self.assertEqual(frame.counts, counts[t])
                    self.assertEqual(frame.parity, parity[t])
            self.assertIsNone(verify.prefix(data, len(tails)))

    def test_corruption(self):
        tails, tapes, counts, _ = lap(8)
        w, verify, data = verifier(8, tapes)
        for key, tape in tapes.items():
            for i, record in enumerate(tape):
                consumed = next(t for t, c in enumerate(counts) if c[key] > i)
                for field, change in mutations(key, record):
                    altered = tape.copy()
                    altered[i] = change
                    bad = {**data, key: w.build(altered)}
                    for t in (consumed, len(tails)-1):
                        self.assertIsNone(verify.prefix(bad, t), (key, i, field, t))
                short = {**data, key: w.slice(data[key], 0, i)}
                self.assertIsNone(verify.prefix(short, consumed), (key, i))

    def test_birth_order(self):
        # Preserve total mass, flags and parity while exchanging distinct amounts.
        n = 8
        tails, tapes, _, _ = lap(n)
        w, verify, data = verifier(n, tapes)
        tested = set()
        for i in range(1, n):
            key = i, 2
            tape = tapes[key]
            for a, b in combinations(range(len(tape)), 2):
                (h, *flags), (other, *rest) = tape[a], tape[b]
                if flags != rest or h == other or h % 2 != other % 2:
                    continue
                altered = tape.copy()
                altered[a], altered[b] = tape[b], tape[a]
                bad = {**data, key: w.build(altered)}
                self.assertIsNone(verify.prefix(bad, len(tails)-1), (i, a, b))
                tested.add(tuple(flags))
        self.assertEqual(tested, {(0, 0), (1, 0), (1, 1)})

    def test_false_singleton_loop(self):
        # Suppress the contact between the middle sites at the all-one row.
        # The alleged row (2,0,2,0) rejoins the true lap one tick later.
        # Site one's ordinary drop sends, ruling out the fake singleton locally.
        tails, tapes, counts, _ = lap(4)
        fake = {k: tape[:counts[4][k]] for k, tape in tapes.items()}
        fake[1, 0][3] = (1, 0, 1, 0, 0)
        fake[1, 1][3] = (0, 0, 0, 0)
        fake[2, 0][3] = (1, 1, 0, 1, 0)
        fake[2, 1][3] = (1, 0, 1, 0)
        after, records = step((Site(2), Site(0), Site(2, 2), Site(0)))
        self.assertEqual(after, tails[3])
        for key, letter in records.items():
            fake[key].append(letter)
        for key, tape in tapes.items():
            fake[key].extend(tape[counts[3][key]:])
        _, verify, data = verifier(4, fake)
        self.assertIsNotNone(verify.prefix(data, 3))
        self.assertIsNone(verify.prefix(data, 4))
        self.assertIsNone(verify.prefix(data, 5))
        self.assertIsNone(verify.prefix(data, 8))

    def test_both_gap_queries(self):
        for n in range(2, 19, 2):
            tails, tapes, _, _ = lap(n)
            w, verify, data = verifier(n, tapes)
            actual = []

            def observe(left, right, w=w, actual=actual):
                def bits(node):
                    return [w.at(node, i) for i in range(w.size[node])]
                actual.append((bits(left), bits(right)))
                # Also exercise the fallback after an exhausted budget.
                return None if len(actual) % 2 else True

            verify.scan.certify = observe
            self.assertIsNotNone(verify.prefix(data, len(tails)-1))
            self.assertEqual(len(actual), 2*n)
            for i in range(1, n):
                groups = []
                for t in range(1, len(tails)-1):
                    if tails[t-1][i].x or not tails[t][i].x:
                        continue
                    if not tails[t][i-1].x:
                        groups.append([t])
                    elif groups:
                        groups[-1].append(t)
                f, b, r = [], [], []
                for group in groups:
                    start, *inner = group
                    f.append(int(bool(inner) and not tails[inner[0]+1][i].x))
                    b.append(int(bool(inner) and all(tails[t][i].x == 1 and
                                                     not tails[t+1][i].x for t in inner)))
                    end = next(t for t in range(start+1, len(tails)) if not tails[t][i].x)
                    r.append(int(not inner and end < len(tails)-1 and i+1 < n and
                                 tails[end][i+1].x > 0))
                self.assertEqual(actual[2*i], (b, r))
                self.assertEqual(actual[2*i+1], (f, r))
                self.assertEqual(b[:-1], b[-2::-1])
                self.assertEqual(r[:-1], r[-2::-1])

    def test_selected_transfer(self):
        # Site 10 sends at tick 54. At tick 58, denying its first
        # collision with site 11 would pass all but the gap test.
        _, tapes, counts, _ = lap(14)
        fake = {k: tape[:counts[59][k]] for k, tape in tapes.items()}
        fake[10, 0][58] = (1, 0, 1, 0, 0)
        fake[10, 1][58] = (0, 0, 0, 0)
        fake[11, 0][58] = (1, 1, 0, 1, 0)
        fake[11, 1][58] = (1, 0, 1, 0)
        _, verify, data = verifier(14, fake)
        self.assertIsNotNone(verify.prefix(data, 58))
        self.assertIsNone(verify.prefix(data, 59))
        verify.scan.certify = lambda f, r: True
        self.assertIsNotNone(verify.prefix(data, 59))

    def test_compressed_repetitions(self):
        n = 4
        tails, tapes, counts, parity = lap(n)
        p, copies = len(tails)-1, 1 << 35
        w, verify, words = verifier(n, tapes, scale=2*p)
        data = {k: repeat(w, word, copies) for k, word in words.items()}
        ticks = copies*p-3
        self.assertIsNone(verify.prefix(data, ticks))
        frame = verify.prefix(data, ticks, unique=False)
        self.assertIsNotNone(frame)
        self.assertEqual(frame.tails, tails[-4])
        self.assertEqual(frame.parity, parity[-1] ^ parity[-4])
        for key in data:
            end = (copies-1)*counts[-1][key]+counts[-4][key]
            self.assertEqual(frame.counts[key], end)
        for key in ((n-1, 0), (n-1, 1), (1, 2)):
            end, word = frame.counts[key], data[key]
            _, change = next(mutations(key, w.at(word, end-1)))
            altered = w.join(w.slice(word, 0, end-1), w.letter(change))
            self.assertIsNone(verify.prefix({**data, key: altered}, ticks, unique=False), key)

    def test_discovery(self):
        for n in range(2, 15, 2):
            counter = Singletons()
            self.assertEqual(counter.packed(n), reference_count(n))
            _, tapes, _, _ = lap(n)
            w = counter.words
            for key, tape in tapes.items():
                self.assertTrue(w.equal(counter.histories[key].data, w.build(tape)), (n, key))
        self.assertGreater(counter.work.copied, 0)

    def test_width(self):
        for n in (1, 3, 5, 13):
            with self.assertRaises(ValueError):
                Singletons().packed(n)
            with self.assertRaises(ValueError):
                Verify(Words(), n)

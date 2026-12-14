from random import Random
import unittest

from crossing_duality import retiming_word
from local_history import inverse
from local_history_words import Words
from snaperz import reference_count, states, sweep
from support_mirror import Mirror, MirrorWords, codes
from support_pairs import Pairs, PairVerify, RunTail, step


def bits(x):
    return tuple(int(t > 0) for t in x) + (0, 0)


class EdgeTests(unittest.TestCase):
    def test_reflected_pairs(self):
        for n in range(1, 8):
            for x in states(n):
                # Direct columns of D X at times 1-n through 1.
                reflected = {0: retiming_word(x)}
                reflected[1] = sweep(reflected[0])
                for a in range(-1, -n, -1):
                    reflected[a] = inverse(reflected[a+1])
                rows = {a: bits(y) for a, y in reflected.items()}
                s = bits(x)
                for i in range(-1, n):
                    def pair(a):
                        return rows[a][i], rows[a][i+1]

                    start = 1 - sum(x[:i+1])
                    stop = 2 - sum(inverse(x)[:i+1])
                    if not s[i]:
                        expected = [(0, s[i+1])]
                        if s[i+1]:
                            self.assertEqual(rows[start][i+2], s[i+2])
                    else:
                        interval = [(1, 0)] + [(1, 1)] * (x[i]-1)
                        self.assertEqual([pair(a) for a in range(start, start+x[i])],
                                         interval)
                        expected = [] if s[i+1] else interval
                    self.assertEqual([pair(a) for a in range(start, stop)], expected)

    def test_mirror_run_rule(self):
        for n in range(1, 9):
            for x in states(n):
                s, v = bits(x), bits(sweep(x))
                for i in range(n):
                    if v[i-1] and v[i]:
                        self.assertTrue(s[i-1])
                        self.assertEqual(v[i+1], s[i])

    def test_splice(self):
        x, y = (3, 0, 1, 2, 0, 1, 0, 1), (3, 0, 1, 0, 1, 2, 1, 0)
        a, b = traces(x, 4)
        c, d = traces(y, 4)
        for rows in (a, b, c, d):
            self.assertEqual(rows[0], rows[3])
            self.assertEqual([bits(z)[5] for z in rows], [1, 1, 0, 1])
        self.assertEqual(sum(x[:6]), sum(y[:6]))
        initial = y[:6] + x[6:]
        self.assertEqual(bits(initial)[4:7], (1, 1, 0))
        self.assertEqual(bits(inverse(initial))[5], 0)
        self.assertEqual(bits(a[1])[5], 1)


def traces(x, length):
    a, b = [x], [retiming_word(x)]
    for _ in range(length-1):
        a.append(inverse(a[-1]))
        b.append(sweep(b[-1]))
    return a, b


def columns(w, rows):
    return [w.build(col) for col in zip(*map(codes, rows))]


class VerifierTests(unittest.TestCase):
    def test_endpoints(self):
        for n in range(1, 7):
            w = MirrorWords()
            for x in states(n):
                a, b = traces(x, n+4)
                for k in (1, 2, n+4):
                    self.assertEqual(w.verify(x, columns(w, a[:k]), columns(w, b[:k])),
                                     a[k-1])

    def test_wrong_rows_and_letters(self):
        rng = Random(134)
        for n in range(2, 9):
            w = MirrorWords()
            for _ in range(20):
                x = (n,) + (0,)*(n-1)
                a, b = traces(x, 3*n+1)
                streams = [columns(w, a), columns(w, b)]
                direction = rng.randrange(2)
                i, j = rng.randrange(n), rng.randrange(1, len(a))
                word = streams[direction][i]
                code = w.at(word, j) ^ 1 << rng.randrange(3)
                streams[direction][i] = w.join(w.slice(word, 0, j),
                                               w.join(w.letter(code), w.slice(word, j+1, len(a))))
                self.assertIsNone(w.verify(x, *streams))
                # Whole rows leave all neighboring support copies consistent.
                rows = (a, b)[direction]
                rows[j] = rows[j-1]
                self.assertIsNone(w.verify(x, columns(w, a), columns(w, b)))

    def test_long_grammar(self):
        x = (5, 0, 0, 0, 0)
        a, b = traces(x, 13)
        w = MirrorWords()

        def copies(rows):
            streams = columns(w, rows)
            for _ in range(25):
                streams = [w.join(word, word) for word in streams]
            return streams

        self.assertEqual(w.verify(x, copies(a), copies(b)), a[-1])

    def test_packed(self):
        m = Mirror()
        for n in range(1, 16):
            got = m.packed(n)
            self.assertEqual(got, reference_count(n))
            self.assertEqual(m.work.copied + m.work.literals, got["period"]-1)
        self.assertGreater(m.work.longest, 1)


class PairTests(unittest.TestCase):
    def test_full_lap(self):
        for n in range(2, 13):
            w, data = Words(), {}
            v = PairVerify(w, n)
            tails = (RunTail(n, 0, 0),) + (RunTail(0, 0, 0),)*(n-1)
            p = 0
            incoming = [[] for _ in tails]
            for t in range(1, reference_count(n)['period']+1):
                p ^= tails[-1].x
                old = tails
                tails, records = step(tails)
                for key, symbol in records.items():
                    data[key] = w.join(data.get(key, 0), w.letter(symbol))
                for i in range(1, n):
                    if not old[i].x and tails[i].x:
                        incoming[i].append([tails[i].x, 0])
                    if old[i].x and (i+1 == n or not old[i+1].x) and tails[i].x:
                        incoming[i][-1][1] = 1
                frame = v.prefix(data, t)
                self.assertEqual((frame.tails, frame.parity), (tails, p))
            for i, entries in enumerate(incoming):
                marked = data.get((i, 2), 0)
                self.assertEqual([w.at(marked, j) for j in range(w.size[marked])],
                                 list(map(tuple, reversed(entries))))

    def test_bad_marker_or_pair(self):
        n = 7
        w, data = Words(), {}
        v = PairVerify(w, n)
        tails = (RunTail(n, 0, 0),) + (RunTail(0, 0, 0),)*(n-1)
        for _ in range(28):
            tails, records = step(tails)
            for key, symbol in records.items():
                data[key] = w.join(data.get(key, 0), w.letter(symbol))
        for key, word in data.items():
            j = w.size[word]//2
            for k, symbol in enumerate(w.at(word, j)):
                altered = list(w.at(word, j))
                altered[k] = symbol ^ 1
                changed = w.join(w.slice(word, 0, j),
                                 w.join(w.letter(tuple(altered)), w.slice(word, j+1, w.size[word])))
                self.assertIsNone(v.prefix({**data, key: changed}, 28))

        for _ in range(22):
            data = {key: w.join(word, word) for key, word in data.items()}
        self.assertIsNone(v.prefix(data, 28 << 22))
        frame = v.prefix(data, 28 << 22, unique=False)
        self.assertEqual((frame.tails, frame.parity), (tails, 0))

    def test_packed(self):
        p = Pairs()
        for n in (1, 2, 5, 9, 15):
            got = p.packed(n)
            self.assertEqual(got, reference_count(n))
            self.assertEqual(p.work.copied + p.work.literals, got['period'])
        self.assertGreater(p.work.longest, 1)

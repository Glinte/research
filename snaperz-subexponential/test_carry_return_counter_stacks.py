"""Check packed prefix verification and discovery from local state visits."""

import unittest
from random import Random

from carry_return_counter_stacks import SiteStacks
from carry_return_stacks import Recorder
from local_history import inverse
from snaperz import reference_count


def trace(counter, n, ticks):
    w = counter.words
    data = {}
    rec = tuple(Recorder(counter.size, counter.split) for _ in range(counter.nodes(n)))
    path = []
    x, previous = (n,) + (0,) * (n - 1), (-1,) * len(rec)
    for _ in range(ticks):
        x = inverse(x)
        previous, event = counter.record(rec, previous, x)
        for key, letter in event.items():
            data[key] = w.join(data.get(key, 0), w.letter(letter))
        path.append((x, previous, event))
    return tuple(c.first for c in rec), data, path


class SiteStackTest(unittest.TestCase):
    def test_prefixes(self):
        for counter in (SiteStacks.piles(5), SiteStacks.contexts(3), SiteStacks.piles(8).windows()):
            for n in (3, 5, 8, 11):
                length = reference_count(n)["period"]
                first, streams, path = trace(counter, n, length + 4)
                for i in sorted({1, 2, length // 2, length - 1}):
                    x, labels, _ = path[i - 1]
                    frame = counter.prefix(n, first, streams, i)
                    self.assertEqual(frame.row, x)
                    self.assertEqual(frame.labels, labels)
                    self.assertEqual(counter.record(frame.recorders, labels, path[i][0]),
                                     path[i][1:])
                self.assertIsNone(counter.prefix(n, first, streams, length))
                self.assertIsNone(counter.prefix(n, first, streams, length + 2))

    def test_payload_faults(self):
        random = Random(274)
        n, ticks = 7, 25
        counter = SiteStacks.piles(2)
        first, streams, _ = trace(counter, n, ticks)
        leaves = [key for key in streams if not key[-1]]
        w = counter.words
        for _ in range(18):
            key = random.choice(leaves)
            word = streams[key]
            index = random.randrange(w.size[word])
            actual = w.at(word, index)
            cell = actual.value
            a, b = cell.neighbors
            changes = [
                cell._replace(pile=cell.pile + 1),
                cell._replace(right=1 - cell.right),
                cell._replace(incoming=cell.incoming + 1),
                cell._replace(neighbors=((a + 1) % 3, b)),
            ]
            for bad in changes:
                altered = w.letter(actual._replace(value=bad))
                new = w.join(w.slice(word, 0, index),
                             w.join(altered, w.slice(word, index + 1, w.size[word])))
                streams[key] = new
                self.assertIsNone(counter.prefix(n, first, streams, ticks))
            streams[key] = word

    def test_ports(self):
        def wire(old, edge, support, flux):
            return ((old + 1) * 2 + support - flux) % 4

        counter = SiteStacks.piles(3).ports(wire)
        n, ticks = 7, 24
        first, streams, path = trace(counter, n, ticks)
        frame = counter.prefix(n, first, streams, ticks - 1)
        self.assertEqual(frame.row, path[-2][0])
        self.assertEqual(counter.record(frame.recorders, frame.labels, path[-1][0]),
                         path[-1][1:])
        w = counter.words
        for key, word in streams.items():
            if key[0] < n or key[2]:
                continue
            actual = w.at(word, 0)
            cell = actual.value
            bad = cell._replace(flux=cell.flux + 4)
            test = streams.copy()
            test[key] = w.join(w.letter(actual._replace(value=bad)),
                               w.slice(word, 1, w.size[word]))
            self.assertIsNone(counter.prefix(n, first, test, ticks))
        for n in range(1, 13):
            self.assertEqual(counter.packed(n), reference_count(n))

    def test_windows(self):
        counter = SiteStacks.piles(7).ports(lambda prev, i, b, f: (f + b) % 8).windows()
        for n in range(1, 9):
            self.assertEqual(counter.packed(n), reference_count(n))
        n, ticks = 7, 24
        first, streams, _ = trace(counter, n, ticks)
        self.assertIsNotNone(counter.prefix(n, first, streams, ticks))
        w = counter.words
        key = next(k for k in streams if k[-1] == -2 and w.size[streams[k]] > 2)
        word = streams[key]
        old = w.at(word, 1)
        bad = old._replace(previous=((old.previous[0] + 1) % 8,) + old.previous[1:])
        streams[key] = w.join(w.slice(word, 0, 1),
                              w.join(w.letter(bad), w.slice(word, 2, w.size[word])))
        self.assertIsNone(counter.prefix(n, first, streams, ticks))

    def test_discovery(self):
        for counter in (SiteStacks.piles(0), SiteStacks.piles(3), SiteStacks.contexts(2)):
            for n in range(1, 12):
                self.assertEqual(counter.packed(n), reference_count(n))
        counter = SiteStacks.piles(3)
        self.assertEqual(counter.packed(16), reference_count(16))
        self.assertGreater(counter.work.copied, 0)


if __name__ == "__main__":
    unittest.main()

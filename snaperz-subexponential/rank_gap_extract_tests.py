"""Cross-check every graph vertex and the two independent time indices."""

from collections import Counter
import unittest

from rank_gap_extract import Builder, Merged, Sites, packed
from rank_gap_root import graph, paths
from rank_gap_root_tests import direct
from rank_release_images import Lap
from snaperz import reference_count


class ExtractTests(unittest.TestCase):
    def test_samples(self):
        for n in range(2, 20):
            lap = Lap(n)
            p = len(lap.rows)
            merged, sites = Merged(n), Sites(n)
            # Later probes can come before earlier ones, and the first
            # power certificate can cross the root during search.
            merged(2*p+5)
            latest = [0]*n
            for t in range(2*p+1):
                if t:
                    mask = lap.masks[(t-1) % p]
                    for b in range(1, n):
                        if mask >> b & 1:
                            latest[b] = t
                expected = lap.rows[t % p], tuple(latest)
                self.assertEqual(merged(t), expected)
                if t <= p:
                    self.assertEqual(sites(t), expected)

    def test_lists(self):
        shared = nonproductive = 0
        for n in range(2, 23):
            complete, sinks, _, _ = direct(Lap(n))
            wanted, hits = graph(n)
            b = Builder(Merged(n))
            full = b.build(n)
            self.assertEqual(full.children(), complete)
            self.assertEqual(full.sinks, tuple(sinks))
            self.assertEqual(full.counts(), paths(complete, n))
            filtered = full.prune()
            self.assertEqual(filtered.children(), wanted)
            self.assertEqual(filtered.counts(), hits)
            nonproductive += len(full.index)-len(filtered.index)
            shared += b.work.reused
            # A child belongs to at most one stored list per possible
            # height of the closing left particle.
            copies = Counter(x for group in full.groups for x in group)
            for x, count in copies.items():
                self.assertLess(count, len(x.row))
            self.assertLessEqual(b.work.levels, b.work.intervals+n*len(full.index))
        self.assertGreater(min(nonproductive, shared), 30)

    def test_answers(self):
        with self.assertRaises(ValueError):
            packed(1)
        for n in range(2, 20):
            expected = reference_count(n)
            for source in (Merged, Sites):
                got, result, work = packed(n, source)
                self.assertEqual(got, expected)
                self.assertEqual(result.children(), graph(n)[0])
                self.assertLessEqual(work.high, 2*expected["period"])
        got, result, work = packed(25)
        self.assertEqual(got, reference_count(25))
        self.assertLess(work.probes, got["period"]//4)
        self.assertGreater(work.high, got["period"])
        self.assertEqual(result.children(), graph(25)[0])

    def test_limit(self):
        source = Merged(13)
        source.limit = 95
        with self.assertRaises(ValueError):
            Builder(source).build(13)

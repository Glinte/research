"""Check packed clock identities and recover edge-counter inputs."""

import unittest
from typing import NamedTuple

from idle_history import Event, Tail, step


class Run(NamedTuple):
    z: int  # empty ticks preceding this interval
    a: int  # initial unpaired positive ticks
    b: int  # final adjacent positive ticks
    gains: tuple
    gap: int

    @property
    def mark(self):
        return int(self.a <= 1 and not any(self.gains) and self.b >= 2)


def records(word):
    # The first run's zeros include any trailing zeros.
    stops = [t for t, e in enumerate(word) if e.occupied and not e.next_occupied]
    n = len(word)
    for i, stop in enumerate(stops):
        t = stops[i-1]+1 if i else stops[-1]+1-n
        start = t
        while not word[start].occupied:
            start += 1
        hit = start
        while hit < stop and word[hit].gap != -1:
            # Hidden ticks are represented by gap = -1.
            hit += 1
        assert t < start <= hit <= stop
        yield Run(start-t, hit-start, stop-hit+1,
                  tuple(e.right for e in word[start:hit]), word[stop].gap)


def project(word):
    # Get the units, including the final discharge gap on every positive b.
    masks = [(e.gap == -1 or e.occupied and not e.next_occupied,
              e.occupied and e.right) for e in word]
    gains, heights, marks = [], [], []
    for t, (left, right) in enumerate(masks):
        if left:
            heights[-1] += 1
            if not right:
                marks[-1] = int(masks[t-1][1])
        else:
            gains.append(int(right))
            heights.append(0)
            marks.append(0)
    return gains, heights, marks


def recover(gains, ends, births, marks):
    # A retained tick followed by a positive LS run contributes
    # a single extra discharge. All 111 ticks are absent.
    s = 0
    data = []
    for e, h, c, q in zip(gains, ends, births, marks, strict=True):
        data.append((s, int(s or c), e, 0))
        s = int(s or c)
        if h:
            assert s
            data.append((s, 0, 0, q))
            s = 0
    u = 0
    events = []
    for s, y, e, q in reversed(data):
        give = int(s and not e and u)
        if s:
            u = e
        events.append(Event(s, y, u, q, give))
        u = int(u or q)
    events.reverse()
    for i, event in enumerate(events):
        if event.occupied and event.next_occupied and not event.right:
            events[i] = event._replace(gap=events[i-1].right)
    return events


class OddTests(unittest.TestCase):
    def check_site(self, word):
        rec = list(records(word))
        gains, heights, marks = project(word)
        ends = [int(h > 0) for h in heights]
        births = ends[::-1]
        self.assertEqual(gains[1:], gains[:0:-1])
        self.assertEqual([x.b for x in rec], [h for h in heights if h])
        self.assertEqual([x.gap for x in rec], [q for h, q in zip(heights, marks) if h])
        hits = [i for i, h in enumerate(ends) if h]
        birth = [i for i, c in enumerate(births) if c]
        r = [x.z+x.a for x in rec]
        n = len(ends)
        for i, x in enumerate(rec):
            self.assertEqual((hits[i]-hits[i-1]-1) % n + 1, r[i])
            self.assertEqual((birth[i]-hits[i-1]-1) % n + 1, x.z)
            self.assertEqual(hits[i]-birth[i], x.a)
            self.assertEqual(r[-i-1], x.a+rec[(i+1) % len(rec)].z)
            self.assertEqual(x.gap, int(any(x.gains[-2:])) + x.mark)
            self.assertEqual(x.gains, rec[-i-1].gains[::-1])
        reduced = [event for event in word if event.gap != -1]
        decoded = recover(gains, ends, births, marks)
        self.assertEqual(len(decoded), len(reduced))
        for t, (event, actual) in enumerate(zip(decoded, reduced)):
            self.assertEqual(event, actual, t)

    def test_packed(self):
        for n in range(2, 26):
            root = (Tail(n),)+(Tail(0),)*(n-1)
            row = root
            words = [[] for _ in row]
            while True:
                after, events = step(row)
                for j in range(1, n):
                    # An omitted 111 has known bits and no transfer.
                    words[j].append(events.get((j, 0), Event(1, 1, 1, -1, 0)))
                row = after
                if row[0].x == n:
                    break
            for j in range(1, n):
                with self.subTest(n=n, site=j):
                    self.check_site(words[j])


if __name__ == '__main__':
    unittest.main()

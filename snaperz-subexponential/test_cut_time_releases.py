import unittest
from collections import Counter, defaultdict

from controlled_peak import positions
from cut_time_releases import Release, Table, branch_counts
from local_score_obstruction import sector
from snaperz import states, sweep


def native(width):
    return (x for x in states(width) if sector(x) in (0, 1))


def lap(x):
    rows = []
    y = x
    while True:
        rows.append(y)
        y = sweep(y)
        if y == x:
            return rows


class ReleaseTests(unittest.TestCase):
    def test_all_native(self):
        table = Table()
        releases = 0
        for n in range(4, 13, 2):
            seen = set()
            counts = defaultdict(Counter)
            for x in native(n):
                if x in seen:
                    continue
                rows = lap(x)
                seen.update(rows)
                particles = list(map(positions, rows))
                for m in range(2, n, 2):
                    r = [p[m-1] for p in particles]
                    letter = "".join({-1: "U", 1: "D", 0: "J"}[b-a]
                                     for a, b in zip(r, r[1:] + r[:1]))
                    events = [i for i, p in enumerate(particles)
                              if letter[i-1] == "J" and p[m] > p[m-1]]
                    actual = [Release.read(y, m) for y in rows]
                    self.assertEqual(events, [i for i, u in enumerate(actual) if u])
                    releases += len(events)
                    for j, i in enumerate(events):
                        start = actual[i]
                        self.assertEqual(start.row(), rows[i])
                        out = table.next(start)
                        key = out.advances, bool(out.slots.length), out.joined.count("J")
                        counts[start.left][key] += 1
                        t = events[(j+1) % len(events)]
                        length = (t-i) % len(rows) or len(rows)
                        self.assertEqual(out.duration, length)
                        self.assertEqual(out.end, actual[t])
                        self.assertEqual(out.visits, sum(y[-1] for y in (rows*2)[i:i+length]))
                        run = (letter*2)[i:i+length]
                        self.assertTrue(run.startswith("D"*out.advances))
                        self.assertTrue(run.endswith(out.joined))
                        for k, slot in enumerate(out.slots):
                            p = particles[(i+out.advances+2*k) % len(rows)]
                            self.assertEqual(slot, p[m+1]-p[m])
            for y, count in counts.items():
                self.assertEqual(branch_counts(y, n-len(y)), count)
        self.assertGreater(releases, 1000)
        for u, _ in table.powers:
            self.assertIn(sector(u), (0, 1))
        for y in table.rises:
            self.assertIn(sector(y), (0, 1))

    def test_roots(self):
        for n in range(4, 27, 2):
            rows = lap((n,) + (0,) * (n-1))
            for m in range(2, n, 2):
                self.assertEqual(Release.root(n, m).row(), rows[n-m])
                out = Table().count(n, m)
                self.assertEqual(out["period"], len(rows))
                self.assertEqual(out["visits"], sum(x[-1] for x in rows))
                self.assertEqual(out["epsilon"], rows[len(rows)//2][-1])

    def test_shared_lower_table(self):
        table = Table()
        out = table.count(34, 16)
        self.assertEqual((out["returns"], out["period"]), (19, 8920))
        self.assertEqual(len(table.rises), 435)
        table.count(36, 16)
        self.assertEqual(len(table.rises), 435)

    def test_huge_slots(self):
        h = 3 * 10**120
        table = Table()
        z, e, slots, visits = table._collision((1, 1, 1, 1, 0, 0, 1, 1), h)
        self.assertEqual(z, (0, 2, 0, 0, 0, 0, 1, 1))
        self.assertEqual(e, 2)
        self.assertEqual(slots.length, h)
        self.assertEqual(slots.count(1), h * 2 // 3)
        self.assertEqual(visits, h)
        self.assertLessEqual(len(table.powers), 4*h.bit_length())

    def test_invalid(self):
        for n, m in ((6, 6), (7, 4), (6, 3), (6, 0)):
            with self.assertRaises(ValueError):
                Release.root(n, m)
        with self.assertRaises(ValueError):
            Release.read((3, 0, 0, 1), 2)


if __name__ == "__main__":
    unittest.main()

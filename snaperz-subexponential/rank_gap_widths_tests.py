"""Certificates for rank-gap-widths.md."""

from itertools import product
import unittest

from rank_gap_widths import (CASES, Period26, Period64, ages, continuation_ages,
                             isolate, observations, period, prefix, radius, spacing)
from rank_gap_word import word


def literal_radius(z, text, length):
    best = -1
    for i in range(length):
        for j in range(i+1, length):
            if z[i % len(z)] == z[j % len(z)]:
                continue
            for r in range(min(i+1, length-j)):
                if any(text[t % len(text)] != text[(t+j-i) % len(text)]
                       for t in (i-r, i+r)):
                    break
                best = max(best, r)
    return best+1


class Widths(unittest.TestCase):
    def test_radius(self):
        for text in product(range(2), repeat=5):
            for d in (4, 8, 11, 24):
                z = (1, 2, 2, 3, 1)
                self.assertEqual(radius(z, text, d), literal_radius(z, text, d))

    def test_packed(self):
        expected = (
            (23, 23, (1, 23, 23, 23), (3137, 7, 7, 3)),
            (42, 23, (21, 21, 21, 21), (205, 205, 205, 205)),
            (120, 45, (60, 60, 60, 60), (183, 183, 183, 183)),
        )
        for case, values in zip(CASES, expected, strict=True):
            rows = isolate(case)
            z, width, full = observations(rows)
            p, alphabet, periods, radii = values
            head = [x.count(0) for x in rows]
            texts = (width, head, list(zip(width, head)), full)
            self.assertEqual(len(rows), p)
            self.assertEqual(len(set(z)), alphabet)
            self.assertEqual(tuple(map(period, texts)), periods)
            self.assertEqual(tuple(radius(z, x, case.length) for x in texts), radii)
            # Width of the first component that is first covered now.
            for t, (f, _) in enumerate(full):
                before = full[t-1][0]
                self.assertEqual(width[t], max(i+1 for i in range(case.width)
                                               if f[i] <= before[i]))
            # Equal contexts at these radii fail even for clipped witnesses.
            mid = radii[0]-1
            other = mid+periods[0]
            raw = word([rows[i % p] for i in range(case.length)])
            self.assertNotEqual(raw[mid], raw[other])
            self.assertEqual((raw[mid], raw[other]), (z[mid % p], z[other % p]))
            widths = [width[i % p] for i in range(case.length)]
            for i, (w, d) in enumerate(zip(widths, spacing(widths))):
                if w == 1:
                    continue
                self.assertGreaterEqual(d, min(i+1, 1+full[(i-1) % p][0][w-1]))
                self.assertLess(min(widths[max(0, i-d+1):i+1].count(w),
                                    widths[i:i+d].count(w)), w)

    def test_fixed_prefixes(self):
        for cls, guard, bound in ((Period26, '1'*25, (24,)),
                                  (Period64, '0'*32, (52, 53))):
            initial = prefix(cls.literal(guard))
            self.assertEqual([x[-1] for x in ages(initial)],
                             list(bound)*(cls.period//len(bound)))
            tables = list(continuation_ages(cls))
            self.assertEqual(len(tables), 4 if cls is Period26 else 6)
            for table in tables:
                for t, age in enumerate(table):
                    self.assertLessEqual(age, bound[t % len(bound)])

    def test_mixed_messages(self):
        for cls, guard in ((Period26, '1'*25), (Period64, '0'*32)):
            seen = set()
            common = None
            for bits in ('00', '01', '10', '11'):
                prog = cls.literal(guard+bits)
                rows = [tuple(prog.position(j, t) for j in range(1, prog.width+1))
                        for t in range(prog.period)]
                obs = list(zip(ages(rows), (x.count(0) for x in rows)))
                if common is not None:
                    self.assertEqual(common, obs)
                common = obs
                self.assertNotIn(rows[0], seen)
                seen.add(rows[0])
                # At phase zero even the maximal row itself is a mark.
                self.assertEqual(word(rows+[rows[0]])[-1], rows[0])

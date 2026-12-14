from collections import Counter
from fractions import Fraction
from itertools import accumulate, combinations, product
from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from defect_front import front
from mass_kernel_launch import (
    census, covers, exceptions, free_probability, horizon_rows, join, launches,
    nodes, orbit, paired_turn, paired_word, reciprocal, records, slack, split,
    stopping_words, tables, wait_path,
)
from mass_kernel_rank import peak_anchors
from peak_gap_stopped import settle
from rank_cover import step
from snaperz import states


class LaunchTest(TestCase):
    def test_isolated_orbits(self):
        for n, table in enumerate(tables(8), 1):
            for word in states(n):
                x = tuple(i for i, a in enumerate(word) for _ in range(a))
                self.assertEqual(x in table, settle(word).in_basin)
                rows = orbit(x)
                if x not in table:
                    self.assertFalse(dict(covers(rows)))
                    continue
                info = table[x]
                times = tuple(next(t for t, y in enumerate(rows)
                                   if y[i]-y[i-1] <= 1) for i in range(1, n))
                self.assertEqual(info.first, times)
                self.assertEqual(info.before, max(y[-1] for y in rows[:info.end or 1]))
                self.assertEqual(info.top, max(y[-1] for y in rows))
                for q, wait in launches(x, info):
                    self.assertEqual(wait, next(t for t, y in enumerate(rows) if y[-1] >= q-1))
                    self.assertGreaterEqual(wait, max(1, info.end))

    def test_launch_bijection(self):
        atlas = list(tables(10))
        for n, table in enumerate(atlas, 1):
            trivial = {tuple(sum(gaps[:i]) for i in range(n))
                       for gaps in product((0, 1), repeat=n-1)}
            self.assertTrue(all(not table[x].end for x in trivial))
            seen = set(trivial)
            for c in range(1, n):
                for x, left in atlas[c-1].items():
                    for q, wait in launches(x, left):
                        for z, right in atlas[n-c-1].items():
                            if right.end >= wait:
                                continue
                            y = join(x, q, z)
                            self.assertNotIn(y, seen)
                            seen.add(y)
                            info = table[y]
                            self.assertEqual((info.cut, info.end), (c, wait))
                            self.assertEqual(split(y, info), (x, q, z))
                            self.assertEqual(info.first, left.first+(wait,)+right.first)
                            self.assertEqual(slack(y, info),
                                             max(c-q, slack(x, left), slack(z, right)))
                            expected = list(nodes(x, left))+[(c, c-q, wait)]
                            expected.extend((i+c, d, t) for i, d, t in nodes(z, right))
                            self.assertEqual(list(nodes(y, info)), expected)
                            for cap, horizon in ((0, 0), (1, 2)):
                                self.assertEqual(exceptions(y, info, cap, horizon),
                                                 sum(d > cap and t > horizon
                                                     for _, d, t in expected))
                            if wait >= len(orbit(z)):
                                self.assertEqual(info.before, q+right.top)
            self.assertEqual(seen, table.keys())

    def test_weighted_append(self):
        for z in (Fraction(3, 2), 1, 2):
            previous = degree = 0
            for n, table in enumerate(tables(9), 1):
                current = sum(z**(n-1-x[-1]) for x in table)
                if n > 1:
                    self.assertEqual((z-1)*current, z*z*previous-degree)
                previous = current
                degree = sum(z**(n-1-info.top) for info in table.values())

    def test_launch_counts(self):
        actual = []
        for n, table in enumerate(tables(10), 1):
            launch, nested = census(table)
            counts = Counter(n-q for x, info in table.items() for q, _ in launches(x, info))
            self.assertEqual(launch, counts)
            actual.append((len(table), sum(launch.values()), nested[0], nested[0]+nested[1]))
        self.assertEqual(actual[-3:], [(1052, 934, 468, 795), (3265, 2855, 1147, 2188),
                                       (10264, 9162, 2795, 6080)])

    def test_slack_contraction(self):
        degrees = Counter()
        for r, table in enumerate(tables(10), 1):
            for d, count in Counter(r-1-v.top for v in table.values()).items():
                degrees[d] += Fraction(count, 4**r)
        z = Fraction(3, 2)
        for cap in range(9):
            eta = Fraction(1, 8*(cap+3)**2)
            low = [2**k*(k+3)*(2*cap+3-k) for k in range(cap+1)]
            factor = 2*sum(low)
            rho = eta/(4*factor)

            def weight(k):
                return low[k] if k <= cap else factor*z**k

            for d in range(2*cap+4):
                total = sum(v*sum(weight(k)*(1 if k <= cap else rho) for k in range(d+j))
                            for j, v in degrees.items())
                self.assertLessEqual(total, (1-eta/2)*weight(d))

    def test_reciprocal(self):
        atlas = list(tables(10))
        for h in range(8):
            denominator = reciprocal(atlas, h)
            self.assertFalse(any(denominator[h+2:]))
            self.assertEqual(denominator[:h+2], reciprocal(atlas[:h+2], h))
            if h > 4:
                continue
            k = h+1
            # Every gap >=h+2 stays free and may be replaced by h+2.
            counts = Counter()
            for gaps in product(range(h+3), repeat=k):
                x = tuple(accumulate(gaps, initial=0))
                for _ in range(h):
                    if x[-1]-x[-2] < 2:
                        break
                    x = step(x)
                if x[-1]-x[-2] >= 2:
                    counts[sum(gaps), k-gaps.count(h+2)] += 1
            for b in (Fraction(1, 3), Fraction(1, 2), Fraction(3, 4)):
                p = sum(n*b**i*(1-b)**j for (i, j), n in counts.items())
                self.assertEqual(free_probability(denominator, b), p)

    def test_product_and_simultaneous_launches(self):
        atlas = list(tables(9))
        for h in range(1, 7):
            for n, table in enumerate(atlas, 1):
                fresh = Counter()
                forced = Counter()
                cuts = Counter()
                for x, info in table.items():
                    for q, wait in launches(x, info):
                        if wait == h:
                            cuts[n-q] += 1
                            if info.end < h:
                                fresh[n-q] += 1
                    if info.end >= h:
                        continue
                    y = x
                    peak = x[-1]
                    for _ in range(h-1):
                        y = step(y)
                        peak = max(peak, y[-1])
                    tail = tuple(i for i in y if i > 0)
                    if tail and step(tail)[-1] > peak:
                        forced[n-2-peak] += 1
                if n == 1:
                    all_launch, forced_launch = [Counter()], [Counter()]
                for c in range(1, n):
                    for d, count in all_launch[c].items():
                        for k, v in forced_launch[n-c].items():
                            fresh[d+k] += count*v
                self.assertEqual(fresh, cuts)
                all_launch.append(cuts)
                forced_launch.append(forced)

    def test_wait_path_weights(self):
        atlas = list(tables(10))
        for n, table in enumerate(atlas, 1):
            for x, info in table.items():
                sequence = list(records(info))
                self.assertEqual(sequence, [(i, h) for i, d, h in nodes(x, info)
                                            if d == i-x[i]
                                            and all(t <= h for t in info.first[:i-1])])
                charge = prefix = 0
                path = list(wait_path(x, atlas))
                self.assertEqual(len(path), len(sequence)+1)
                for j, (v, h, degree, draw) in enumerate(path):
                    self.assertLessEqual(atlas[len(v)-1][v].end, h)
                    prefix += len(v)
                    lower = atlas[prefix-1][x[:prefix]]
                    available = prefix-1-lower.before
                    charge += 2*len(v)-degree
                    self.assertEqual(charge, 2*prefix-available)
                    if draw is not None:
                        self.assertGreater(draw, 0)
                        self.assertEqual(prefix, sequence[j][0])
                        self.assertEqual(available-draw, prefix-x[prefix])
                        charge += draw
                    else:
                        charge += available-(prefix-1-lower.top)
                self.assertEqual(charge, 2*n-(n-1-info.top))

    def test_horizon_weights(self):
        atlas = list(tables(10))
        for h in range(7):
            tail = Fraction(1)
            for n, table in enumerate(atlas, 1):
                actual = atom = 0
                for path, degree in horizon_rows(table, h):
                    actual += Fraction(2**(n-1-path[0][-1]), 4**(n-1))
                    atom += Fraction(2**degree, 4**n)
                    t, ranks = peak_anchors(path)
                    y = path[t]
                    pos = (0, *sorted(ranks), n-1)
                    slacks = [j-i-y[j]+y[i] for i, j in zip(pos, pos[1:])]
                    self.assertFalse(any(slacks[1:-1]))
                    self.assertGreaterEqual(slacks[0]+slacks[-1], degree)
                self.assertEqual(tail, actual)
                tail -= atom

    def test_inverse_stopping_words(self):
        for n, table in enumerate(tables(7), 1):
            expected = [{} for _ in range(6)]
            for bars in combinations(range(2*n), n):
                edges = (-1, *bars, 2*n)
                word = tuple(j-i-1 for i, j in zip(edges, edges[1:]))
                row = word
                used = set()
                for layer in expected:
                    used.update(i for i, v in enumerate(row) if v)
                    end = next((i for i in range(n+1) if i not in used), None)
                    if end is not None and not any(word[end:]):
                        layer[word[:end+1]] = tuple(i for i, v in enumerate(row)
                                                    for _ in range(v))
                    row = inverse_sweep(row)
            for h, layer in enumerate(expected):
                words = list(stopping_words(table, h))
                self.assertEqual(dict(words), layer)
                self.assertEqual(len(words), len(layer))
                for word, _ in words:
                    self.assertTrue(all(v >= i for i, v in
                                        enumerate(accumulate(word[:-1]), 1)))

    def test_paired_turn(self):
        for c, mass in product(range(7), range(13)):
            before = {(d, mass-d) for d in range(mass+1)}
            self.assertEqual({paired_turn(c, d, e) for d, e in before}, before)
            for d, e in before:
                target = paired_word(paired_turn(c, d, e))
                for f in range(3):
                    word = paired_word((c, d, e, f))
                    self.assertEqual(inverse_sweep(word)[1:3], target)

    def test_paired_words(self):
        for n, table in enumerate(tables(8), 1):
            if n % 2:
                continue
            expected = [set() for _ in range(6)]
            m = n//2
            for stars in combinations(range(n+m), m):
                letters = [0]*(n+1)
                for i, j in enumerate(stars):
                    letters[j-i] += 1
                for stagger in (False, True):
                    word = paired_word(letters, stagger)
                    row = word
                    used = set()
                    for layer in expected:
                        used.update(i for i, v in enumerate(row) if v)
                        end = next((i for i in range(n+1) if i not in used), None)
                        if end is not None and sum(word[:end]) == n:
                            layer.add(word[:end+1])
                            self.assertEqual(sum(letters[:end+1]), m)
                        row = inverse_sweep(row)
            for h, layer in enumerate(expected):
                actual = set()
                for word, y in stopping_words(table, h):
                    if front(tuple(y.count(i) for i in range(n))) is None:
                        self.assertEqual(word[0] % 2, (y.count(0)+h) % 2)
                        actual.add(word)
                self.assertEqual(actual, layer)

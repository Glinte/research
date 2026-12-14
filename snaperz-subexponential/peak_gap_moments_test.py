"""Check the two fixed-window suffix factorizations by direct sweeps."""

from collections import Counter
from fractions import Fraction
from math import comb
from unittest import TestCase

from mass_kernel_launch import tables
from rank_cover import step
from snaperz import states


def observe(x, steps):
    """Return the rightmost uncontacted cut's suffix and relative motion."""
    missing = set(range(1, len(x)))
    initial = x
    motion = []
    for _ in range(steps):
        motion.append(x[-1] - initial[-1])
        missing = {i for i in missing if x[i] - x[i-1] > 1}
        x = step(x)
    c = max(missing, default=0)
    return tuple(p - initial[c] for p in initial[c:]), tuple(motion)


class MomentTest(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.basin = list(tables(8))
        cls.catalan = [
            [tuple(i for i, a in enumerate(row) for _ in range(a))
             for row in states(n)] for n in range(1, 9)
        ]

    def test_terminal_slack(self):
        for n, rows in enumerate(self.catalan, 1):
            self.assertEqual(Counter(n-1-x[-1] for x in rows),
                             {d: comb(2*n-2-d, n-1) - comb(2*n-2-d, n)
                              for d in range(n)})

    def test_ballot_transition(self):
        from peak_gap_moments import ballot_mass

        for start in range(7):
            law = {start: Fraction(1)}
            for h in range(18):
                self.assertEqual(law, {d: ballot_mass(start, h, d)
                                       for d in range(start+h+1)
                                       if h or d == start})
                self.assertEqual(sum((d+2)*p for d, p in law.items()), start+2)
                self.assertEqual(ballot_mass(start, h, start+h+1), 0)
                new = Counter()
                for d, p in law.items():
                    for g in range(d+2):
                        new[d+1-g] += p / 2**(g+1)
                law = new

    def test_critical_stopping(self):
        from peak_gap_moments import critical_prefixes

        rows = list(critical_prefixes(11))
        survive = conditioned = Fraction(1)
        for n, x in enumerate(rows, 1):
            self.assertEqual(x.width, n)
            self.assertEqual(x.surviving_square+x.stopped_square, 2*x.capped_mean)
            if n > len(self.basin)+1:
                continue
            self.assertEqual(x.survive, survive)
            self.assertEqual(x.conditioned, conditioned)
            if n <= len(self.basin):
                for info in self.basin[n-1].values():
                    d = n-1-info.top
                    p = Fraction(2**d, 4**n)
                    survive -= p
                    conditioned -= d*p/2

    def test_record_product_logarithm(self):
        from mass_kernel_launch import launches
        from peak_gap_moments import critical_prefixes

        def log_coefficients(series):
            # F' = F (log F)' for a series with constant term one.
            self.assertEqual(series[0], 1)
            result = [Fraction(0)]
            for n in range(1, len(series)):
                terms = sum(k*result[k]*series[n-k] for k in range(1, n))
                result.append(series[n] - terms/Fraction(n))
            return result

        limit = len(self.basin)
        by_time = {}
        for n, table in enumerate(self.basin, 1):
            for x, info in table.items():
                for q, h in launches(x, info):
                    series = by_time.setdefault(h, [1]+[0]*limit)
                    series[n] += Fraction(2**(n-q), 4**n)
        stats = list(critical_prefixes(limit+1))
        logs = log_coefficients([s.survive for s in stats])
        parts = [log_coefficients(s) for s in by_time.values()]
        stopped = [0]+[s.survive-t.survive for s, t in zip(stats, stats[1:])]
        renewal = log_coefficients([1]+[-p for p in stopped[1:]])
        for n in range(1, limit+1):
            self.assertEqual(logs[n], Fraction(1, n)+renewal[n])
            self.assertEqual(logs[n], Fraction(3, 4)**n/n+sum(v[n] for v in parts))

    def test_suffix_and_motion(self):
        for horizon in (1, 2, 3, 5, 9, 20):
            for domain in (self.basin, self.catalan):
                h = [1]
                for n, rows in enumerate(domain, 1):
                    observed = Counter()
                    count = 0
                    for x in rows:
                        y, motion = observe(x, horizon)
                        observed[y, motion] += 1
                        top = n-1 if domain is self.catalan else rows[x].top
                        count += top - x[-1] - max(motion)
                    expected = Counter()
                    for r, atlas in enumerate(self.basin[:n], 1):
                        for y, info in atlas.items():
                            if info.end < horizon:
                                expected[y, observe(y, horizon)[1]] += h[n-r]
                                self.assertTrue(all(b-a <= horizon for a, b in zip(y, y[1:])))
                    self.assertEqual(observed, expected)
                    h.append(count)


class MotionPolynomialTest(TestCase):
    def test_motion_across_both_domains(self):
        from peak_gap_moments import count_words, motion_polynomials
        from snaperz import catalan_number

        for h in range(7):
            polynomials = motion_polynomials(h)
            longer = motion_polynomials(h, 9)
            self.assertEqual(longer, {v: p+(0,)*(8-h) for v, p in polynomials.items()})
            self.assertEqual(polynomials[(1,)*h], (0,)*h+(1,))
            sizes = [catalan_number(n) for n in range(1, 10)]
            for n in range(1, 10):
                measured = Counter()
                for row in states(n):
                    x = tuple(i for i, a in enumerate(row) for _ in range(a))
                    _, displacement = observe(x, h+1)
                    measured[tuple(b-a for a, b in zip(displacement, displacement[1:]))] += 1
                expected = Counter({v: count_words(p, sizes, n)
                                    for v, p in polynomials.items()})
                self.assertEqual(measured, expected)

    def test_excursion_identity(self):
        from mass_kernel_launch import reciprocal
        from peak_gap_moments import free_polynomial, motion_polynomials

        atlas = list(tables(9))
        for h in range(22):
            p = free_polynomial(h, 9)
            self.assertEqual(p, tuple(sum(d.values()) for d in reciprocal(atlas, h)))
            if h < 8:
                self.assertEqual(p, motion_polynomials(h+1, 9)[(0,)*(h+1)])
        self.assertEqual([free_polynomial(h, 9)[8] for h in (17, 18, 19, 20)],
                         [-98, -97, -96, -97])

    def test_canonical_coefficient(self):
        from peak_gap_moments import motion_polynomials
        from snaperz import reference_count

        for n in range(2, 8):
            m = n-1
            period = reference_count(n)["period"]
            for length in (1, period-1, period, period+1):
                polys = motion_polynomials(length+m-1, n)
                hits = positive = 0
                for word, coeff in polys.items():
                    starts = [i for i in range(length) if word[i:i+m] == (1,)*m]
                    if starts:
                        hits += coeff[m]
                        if sum(word[:starts[0]+m]) == 0:
                            positive += coeff[m]
                self.assertEqual(hits, min(length, period))
                if length >= period:
                    self.assertEqual(positive % 2, reference_count(n)["epsilon"])


class RingLogTest(TestCase):
    def test_ring_last_sites(self):
        from itertools import combinations
        from mass_kernel_launch import launches
        from peak_gap_moments import ring_activation

        limit = 8
        counts = Counter()
        marked = Counter()
        single = Counter()
        for n in range(1, limit+1):
            for m in range(1, n+2):
                for cuts in combinations(range(n+m-1), m-1):
                    edges = (-1, *cuts, n+m-1)
                    x = tuple(j-i-1 for i, j in zip(edges, edges[1:]))
                    event = ring_activation(x)
                    if event is None:
                        continue
                    self.assertLessEqual(m, n)
                    h, last = event
                    if h == 0:
                        self.assertTrue(all(x))
                        continue
                    key = (n, m, h)
                    counts[key] += 1
                    if m-1 in last:
                        marked[key] += 1
                        if len(last) == 1:
                            single[key] += 1

        predicted = Counter()
        for n, table in enumerate(tables(limit), 1):
            for x, info in table.items():
                for q, h in launches(x, info):
                    predicted[n, q, h] += 1
        self.assertEqual(marked, predicted)

        # A nonempty ordered list of pieces contributes m/k labelled
        # ring rows when there are k sites activated on the final tick.
        lists = Counter()
        rings = Counter()
        power = single
        k = 1
        while power:
            longer = Counter()
            for (n, m, h), count in power.items():
                lists[n, m, h] += count
                rings[n, m, h] += Fraction(m*count, k)
                for (a, b, j), size in single.items():
                    if n+a <= limit and j == h:
                        longer[n+a, m+b, h] += count*size
            power = longer
            k += 1
        self.assertEqual(lists, marked)
        self.assertEqual(rings, counts)


class ErodibleFactorsTest(TestCase):
    def test_isolated_parts_and_reassembly(self):
        from peak_gap_moments import activation_parts

        limit = 9
        self.assertEqual(activation_parts(()), ())
        strict = []
        assembled = {(): ()}
        for n, table in enumerate(tables(limit), 1):
            actual = {}
            for x in states(n):
                pieces = activation_parts(x)
                p = tuple(i for i, size in enumerate(x) for _ in range(size))
                self.assertEqual(pieces is not None, p in table and table[p].top == n-1)
                if pieces is None:
                    continue
                actual[x] = pieces
                if len(pieces) == 1:
                    strict.append(pieces[0])

            # Construct the whole next class from smaller classes by
            # prepending any admissible block, plus the single blocks.
            layers = {}
            for h, block in strict:
                for v, prev in assembled.items():
                    if len(block)+len(v) != n or (prev and prev[0][0] > h):
                        continue
                    self.assertNotIn(block+v, layers)
                    layers[block+v] = ((h, block),)+prev
            self.assertEqual(layers, actual)
            assembled.update(layers)

    def test_two_terminal_cutoffs(self):
        from mass_kernel_launch import reciprocal
        from peak_gap_moments import activation_parts
        from cut_reflection import inverse_sweep

        atlas = list(tables(9))
        counts = Counter()
        for n in range(1, len(atlas)):
            for x in states(n):
                pieces = activation_parts(x)
                if pieces is None:
                    continue
                first = 0
                y = x
                while not y[-1]:
                    y = inverse_sweep(y)
                    first += 1
                self.assertEqual(first, pieces[-1][0])
                counts[n, pieces[0][0], first] += 1

        # Right-to-left series division at every cutoff.
        for start in range(6):
            for end in (start, start+1, 10, 30):
                den = [c[0] for c in reciprocal(atlas, end)]
                num = ([1] if start == 0 else
                       [c[0] for c in reciprocal(atlas, start-1)])
                series = [1]+[sum(v for (j, h, k), v in counts.items()
                                  if j == n and start <= k <= h <= end)
                              for n in range(1, len(atlas))]
                for n in range(len(atlas)):
                    self.assertEqual(sum(den[k]*series[n-k] for k in range(n+1)),
                                     num[n] if n < len(num) else 0)

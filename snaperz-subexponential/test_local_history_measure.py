"""Verify the C++ substring maxima using forward laps and literal sets."""

import pathlib
import shutil
import subprocess
import tempfile
import unittest
from fractions import Fraction
from itertools import pairwise

from arithmetic_return_family import inverse_sweep
from snaperz import states, sweep


def forward_lap(n):
    root = (n,) + (0,) * (n-1)
    state = sweep(root)
    rows = []
    while state != root:
        rows.append(state)
        state = sweep(state)
    return rows[::-1]


def peak(word):
    d, k = 0, 1
    for size in range(1, len(word)+1):
        windows = len(word)-size+1
        if windows*k <= size*d:
            break
        count = len({word[t:t+size] for t in range(windows)})
        if count*k > size*d:
            d, k = count, size
    return d, k


def incident_words(rows, i, mode):
    a = [bool(i and r[i-1] and r[i]) for r in rows]
    c = [bool(i+1 < len(r) and r[i] and r[i+1]) for r in rows]
    if mode == "opposite":
        return (tuple((hit, c[-t]) for t, hit in enumerate(a)),)
    starts = [t for t, r in enumerate(rows) if i and r[i] and not rows[t-1][i]]
    for j, g in enumerate(starts):
        # Selection is equivalent to an even birth pile. A selected run
        # discharges only once iff it has no discharge before its first hit.
        if rows[g][i] % 2:
            continue
        s = a.index(True, g)
        if c[g] and rows[starts[j-1]][i] % 2 == 0:
            a[s] = 2
        if all(c[g:s]):
            c[s] = 2
    return tuple(a), tuple(c)


def singleton_words(rows, i):
    p = len(rows)
    starts = [t for t, x in enumerate(rows) if x[i] and not rows[t-1][i]]
    stops = [t+1 for t, x in enumerate(rows) if x[i] and not rows[(t+1) % p][i]]
    selected = [rows[t][i] % 2 == 0 for t in starts]
    after = [t < p and i+1 < len(rows[0]) and rows[t][i+1] > 0 for t in stops]
    full, sparse, both = [], [], []
    for k, chosen in enumerate(selected):
        if not chosen:
            continue
        following = k+1 < len(starts)
        singleton = following and stops[k+1] == starts[k+1]+1
        r = after[k] and following and selected[k+1]
        end = k+1
        while end < len(starts) and not selected[end]:
            end += 1
        # A singleton has unit birth pile iff its drop leaves the right site empty.
        units = end > k+1 and all(stops[j] == starts[j]+1 and not after[j]
                                  for j in range(k+1, end))
        full.append((singleton, after[k]))
        sparse.append((singleton, r))
        both.append((units, r))
    return tuple(full), tuple(sparse), tuple(both)


def visible_words(rows, i):
    p = len(rows)
    starts = [t for t, x in enumerate(rows) if x[i] and not rows[t-1][i]]
    stops = [t+1 for t, x in enumerate(rows) if x[i] and not rows[(t+1) % p][i]]
    left = [bool(x[i-1]) for x in rows]
    right = [i+1 < len(x) and bool(x[i+1]) for x in rows]
    marked = [int(left[t] and x[i] > 0) for t, x in enumerate(rows)]
    visible, drops = [], []
    for k, (start, stop) in enumerate(zip(starts, stops, strict=True)):
        hit = left.index(True, start, stop)
        if hit > start and right[start] and left[starts[k-1]]:
            marked[hit] = 2
        if stop == start+1 and rows[start][i] == 1:
            continue
        visible.append(k)
        discharges = [t for t in range(start, stop) if not right[t]]
        g = q = -1
        if len(discharges) > 1:
            g = discharges[-1]-discharges[-2]-1
            q = rows[stop-1][i]-1
        drops.append((stop-hit, g, q))
    gaps = tuple((nxt > k+1, right[stops[k] % p])
                 for k, nxt in pairwise(visible+[len(starts)]))
    return tuple(marked), gaps, tuple(drops)


def flux_words(rows, i):
    p = len(rows)
    starts = [t for t, x in enumerate(rows) if x[i] and not rows[t-1][i]]
    stops = [t+1 for t, x in enumerate(rows) if x[i] and not rows[(t+1) % p][i]]
    marked = [int(bool(x[i-1] and x[i])) for x in rows]
    right = [i+1 < len(x) and bool(x[i+1]) for x in rows]
    visible = []
    for k, (start, stop) in enumerate(zip(starts, stops, strict=True)):
        hit = marked.index(1, start, stop)
        if not any(right[t] or rows[t][i] > 1 for t in range(start, stop)):
            if start < hit:
                marked[start] = 4
            continue
        multiple = right[start:stop].count(False) > 1
        visible.append((k, multiple))
        if start < hit:
            marked[hit] = 2+multiple
    gaps = tuple((b > a+1, right[stops[a] % p])
                 for (a, m), (b, n) in pairwise(visible) if m and n)
    return tuple(marked), gaps


def token_words(rows, i, prediction=False):
    p = len(rows)
    starts = [t for t, x in enumerate(rows) if x[i] and not rows[t-1][i]]
    stops = [t+1 for t, x in enumerate(rows) if x[i] and not rows[(t+1) % p][i]]
    plain = bytearray(int(bool(x[i-1] and x[i])) for x in rows)
    right = [i+1 < len(x) and bool(x[i+1]) for x in rows]
    d, e = plain.copy(), plain.copy()
    waits = []
    for start, stop in zip(starts, stops, strict=True):
        hit = plain.index(1, start, stop)
        u, sent = right[start], right[stop % p]
        visible = any(right[t] or rows[t][i] > 1 for t in range(start, stop))
        multiple = visible and right[start:stop].count(False) > 1
        # Use the discharge identities independently of the C++ length tests.
        if prediction:
            a = hit-start
            d[hit] += (a > 0) + 2*(multiple or u)
            e[hit] = d[hit] + 4*(multiple or sent)
            if not a or visible:
                waits.append((a, stop-hit > 1 if not a else True))
        else:
            d[hit] += u + 2*multiple
            e[hit] += u + 2*(multiple or u) + 4*(multiple or sent)
    if prediction:
        reduced = tuple(a for a, _ in waits)
        selected = tuple(a for a, q in waits if q)
        positive = tuple(a for a, _ in waits if a)
        return bytes(e), bytes(d), tuple(waits), reduced, selected, positive
    return bytes(plain), bytes(d), bytes(e)


def first_hit_words(rows, i):
    p = len(rows)
    starts = [t for t, x in enumerate(rows) if x[i] and not rows[t-1][i]]
    stops = [t+1 for t, x in enumerate(rows) if x[i] and not rows[(t+1) % p][i]]
    right = [i+1 < len(x) and bool(x[i+1]) for x in rows]
    # Move the silent birth mark of the flux oracle to its first collision.
    full = bytearray(flux_words(rows, i)[0])
    for start in starts:
        if full[start] == 4:
            full[start] = 0
            full[full.index(1, start)] = 4
    block, kept = full.copy(), full.copy()
    phase = 0
    previous = None
    for k, (start, stop) in enumerate(zip(starts, stops, strict=True)):
        hit = next(t for t in range(start, stop) if rows[t][i-1])
        gap = (hit-stops[k-1]) % p
        b, label = stop-hit, full[hit]
        if phase is not None:
            assert phase == right[start]
        if label == 2:
            block[hit] = 2 if b == 1 else 1
            kept[hit] = 2 if b == 1 and gap > 5 and phase is None else 1
            phase = 1 if b == 1 or gap <= 5 else None
        elif label == 3:
            block[hit] = 5 if right[start] else 3
            kept[hit] = block[hit] if phase is None and gap != 2 else 3
            phase = 0 if gap == 2 else 1 if b == 1 else None
        elif label == 4:
            phase = 0
        elif gap == 1 and previous is not None:
            phase = 1 if previous[0] > 1 else 0 if previous[1] == 1 else None
        else:
            phase = None
        previous = b, label
    return bytes(full), bytes(block), bytes(kept)


def multiple_words(rows, i):
    p = len(rows)
    starts = [t for t, x in enumerate(rows) if x[i] and not rows[t-1][i]]
    stops = [t+1 for t, x in enumerate(rows) if x[i] and not rows[(t+1) % p][i]]
    plain = tuple(bool(x[i-1] and x[i]) for x in rows)
    full, ends = list(plain), list(plain)
    if i+1 < len(rows[0]):
        # A nonfinal discharge occurs exactly when the right neighbor
        # is absent sometime before the episode's final tick.
        active = {k for k, (a, b) in enumerate(zip(starts, stops, strict=True))
                  if any(not x[i+1] for x in rows[a:b-1])}
        for k in active:
            hit = plain.index(True, starts[k], stops[k])
            full[hit] = 2
            prev, nxt = (k-1) % len(starts), (k+1) % len(starts)
            if (prev not in active or nxt not in active or (starts[k]-stops[prev]) % p > 3
                    or (starts[nxt]-stops[k]) % p > 3):
                ends[hit] = 2
    return plain, tuple(full), tuple(ends), visible_words(rows, i)[0]


def recover(word, first, last):
    """Reconstruct right supports from occupancy and two endpoint bits."""
    out = [first]
    for t in range(1, len(word)-1):
        x, y, z = word[t-1:t+2]
        if y and (y, z) != (1, 1):
            out.append(z >= 2)
        else:
            out.append(x >= 2 or out[-1])
    if len(word) > 1:
        out.append(last)
    return tuple(out)


def recover_even(word, last):
    out = [last]
    for t in range(len(word)-2, -1, -1):
        x, y = word[t:t+2]
        out.append((y >= 2 or (x, y) == (1, 1)) if x else out[-1])
    return tuple(reversed(out))


def pair_grammar(rules):
    """Four topologically ordered variants per occupancy rule.

    A leaf is a one-element tuple. An internal rule holds two child IDs.
    Variant 4*i + 2*c + b takes incoming bit c and prescribed last bit b.
    """
    first, last, before, out = [], [], [], []
    for rule in rules:
        if len(rule) == 1:
            y, = rule
            first.append(y)
            last.append(y)
            before.append([0, 1])
            out.extend([((y, b),) for b in (0, 1)] * 2)
            continue
        u, v = rule
        first.append(first[u])
        last.append(last[v])
        y, z = last[u], first[v]
        bits = []
        for c in range(2):
            left = int(z >= 2) if y and (y, z) != (1, 1) else before[u][c]
            right = int(left or y >= 2)
            bits.append(before[v][right])
            for b in range(2):
                out.append((4*u + 2*c + left, 4*v + 2*right + b))
        before.append(bits)
    return out


class Lift(unittest.TestCase):
    def test_arbitrary_states(self):
        for n in range(1, 9):
            for x in states(n):
                rows = (sweep(x), x, inverse_sweep(x))
                for i in range(n):
                    word = tuple(y[i] for y in rows)
                    bits = tuple(i+1 < n and y[i+1] > 0 for y in rows)
                    self.assertEqual(recover(word, bits[0], bits[-1]), bits)

    def test_laps(self):
        for n in range(2, 25):
            rows = forward_lap(n)
            for i in range(n):
                word = tuple(y[i] for y in rows)
                bits = tuple(i+1 < n and y[i+1] > 0 for y in rows)
                self.assertEqual(recover(word, bits[0], bits[-1]), bits)
                if n % 2 == 0:
                    self.assertEqual(recover_even(word, bits[-1]), bits)

    def test_four_distinct_lifts(self):
        rows = forward_lap(27)
        word = (1, 1, 0, 6, 0, 1, 1)
        bits = set()
        for t in (489, 954, 983, 4705):
            block = rows[t-1:t-1+len(word)]
            self.assertEqual(tuple(x[17] for x in block), word)
            actual = tuple(x[18] > 0 for x in block)
            self.assertEqual(recover(word, actual[0], actual[-1]), actual)
            bits.add(actual)
        self.assertEqual(bits, {(a, 0, 0, 0, 1, 1, b) for a in range(2) for b in range(2)})

    def test_grammar(self):
        for n in range(2, 20):
            rows = forward_lap(n)
            for i in range(n):
                ids = {}

                def build(word, ids=ids):
                    if len(word) == 1:
                        key = word
                    else:
                        m = len(word)//2
                        key = (build(word[:m]), build(word[m:]))
                    return ids.setdefault(key, len(ids))

                root = build(tuple(x[i] for x in rows))
                rules = pair_grammar(ids)
                self.assertEqual(len(rules), 4*len(ids))

                def expand(node, rules=rules):
                    rule = rules[node]
                    if len(rule) == 1:
                        return rule
                    u, v = rule
                    self.assertLess(max(u, v), node)
                    return expand(u) + expand(v)

                pairs = tuple((x[i], i+1 < n and x[i+1] > 0) for x in rows)
                target = 4*root + 2*pairs[0][1] + pairs[-1][1]
                self.assertEqual(expand(target), pairs)


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class LocalHistory(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = pathlib.Path(tmp.name) / "measure"
        source = pathlib.Path(__file__).with_name("local_history_measure.cpp")
        subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", cls.exe], check=True)

    def compare(self, n, rows, cap=None, site=None):
        cmd = [self.exe, str(n)]
        if cap is not None:
            cmd.append(str(cap))
        if site is not None:
            cmd.append(str(site))
        output = subprocess.check_output(cmd, text=True).splitlines()
        history = rows[:cap]
        status = "lap" if len(history) == len(rows) else "cap"
        self.assertEqual(output[0], f"{status} {len(history)}")
        self.assertEqual(output[1],
                         "site pair_d pair_k occupancy_d occupancy_k support_d support_k")
        sites = range(n) if site is None else [site]
        self.assertEqual(len(output), len(sites)+5)
        expected = []
        for i, line in zip(sites, output[2:]):
            pair = tuple((x[i], i+1 < n and x[i+1] > 0) for x in history)
            occupancy = tuple(x[i] for x in history)
            support = tuple(x[i] > 0 for x in history)
            row = (i, *peak(pair), *peak(occupancy), *peak(support))
            self.assertEqual(tuple(map(int, line.split())), row, (n, cap, i))
            expected.append(row)
        for j, name, line in zip((1, 3, 5), ("pair", "occupancy", "support"), output[-3:]):
            row = max(expected, key=lambda a: Fraction(a[j], a[j+1]))
            label, i, d, k, ratio = line.split()
            self.assertEqual(label, name)
            self.assertEqual((int(i), int(d), int(k)), (row[0], row[j], row[j+1]))
            self.assertAlmostEqual(float(ratio), row[j]/row[j+1], places=7)

    def test_complete(self):
        for n in range(1, 21):
            self.compare(n, forward_lap(n))

    def test_caps_and_sites(self):
        rows = forward_lap(28)
        for cap in (0, 1, 25, 137):
            self.compare(28, rows, cap)
        for i in (0, 7, 18, 27):
            self.compare(28, rows, 357, i)
        for cap in (32, 33, 34):
            self.compare(12, forward_lap(12), cap)

    def test_width_above_byte_range(self):
        n = 300
        x = (n,) + (0,) * (n-1)
        rows = []
        for _ in range(101):
            x = inverse_sweep(x)
            rows.append(x)
        for i in (0, 1, 23, n-1):
            self.compare(n, rows, 100, i)

    def test_collisions(self):
        for n in [*range(1, 21), 24]:
            rows = [(n,) + (0,)*(n-1)] + forward_lap(n)
            cmd = [self.exe, "--collisions", str(n)]
            sites = range(n)
            status = "lap"
            if n == 24:
                cmd.extend(["57", "8"])
                rows, sites, status = rows[:58], [8], "cap"
            out = subprocess.check_output(cmd, text=True).splitlines()
            self.assertEqual(out[:2], [f"{status} {len(rows)}", "site D_d D_k E_d E_k"])
            expected = []
            for i in sites:
                pair = tuple((i > 0 and x[i-1] > 0 and x[i] > 0,
                              i+1 < n and x[i] > 0 and x[i+1] > 0) for x in rows)
                edge = tuple(left for left, _ in pair)
                expected.append((i, *peak(pair), *peak(edge)))
            self.assertEqual([tuple(map(int, line.split())) for line in out[2:-2]], expected)
            for j, name, line in zip((1, 3), "DE", out[-2:]):
                row = max(expected, key=lambda a: Fraction(a[j], a[j+1]))
                label, i, d, k, ratio = line.split()
                self.assertEqual(label, name)
                self.assertEqual((int(i), int(d), int(k)), (row[0], row[j], row[j+1]))
                self.assertAlmostEqual(float(ratio), row[j]/row[j+1], places=7)

    def test_incident_masks(self):
        for mode, labels, widths in (("opposite", "V", range(1, 16)),
                                     ("positive", "AC", range(2, 17, 2))):
            for n in widths:
                rows = [(n,)+(0,)*(n-1)] + forward_lap(n)
                cmd = [self.exe, "--"+mode, str(n)]
                out = subprocess.check_output(cmd, text=True).splitlines()
                header = "site"+"".join(f" {k}_d {k}_k" for k in labels)
                self.assertEqual(out[:2], [f"lap {len(rows)}", header])
                fields = {k: [] for k in labels}
                if mode == "positive":
                    fields["P"] = []
                for i, line in enumerate(out[2:2+n]):
                    expected = [i]
                    for k, word in zip(labels, incident_words(rows, i, mode), strict=True):
                        d, size = peak(word)
                        expected.extend((d, size))
                        fields[k].append((i, d, size))
                        if mode == "positive":
                            fields["P"].append((i, d, size))
                    self.assertEqual(list(map(int, line.split())), expected, (mode, n, i))
                for k, line in zip(fields, out[2+n:], strict=True):
                    best = max(fields[k], key=lambda v: Fraction(v[1], v[2]))
                    label, *values, ratio = line.split()
                    self.assertEqual(label, k)
                    self.assertEqual(tuple(map(int, values)), best)
                    self.assertAlmostEqual(float(ratio), best[1]/best[2])
                if n == 14:
                    single = subprocess.check_output(cmd+[str(len(rows)-1), "6"], text=True)
                    self.assertEqual(single.splitlines()[:3], [*out[:2], out[8]])
                    short = subprocess.run(cmd+[str(len(rows)-2)], capture_output=True, check=False)
                    self.assertNotEqual(short.returncode, 0)
                    self.assertFalse(short.stdout)

    def test_singletons(self):
        for n in range(2, 21, 2):
            rows = [(n,)+(0,)*(n-1)] + forward_lap(n)
            cmd = [self.exe, "--singletons", str(n)]
            out = subprocess.check_output(cmd, text=True).splitlines()
            self.assertEqual(out[:2], [f"lap {len(rows)}", "site R_d R_k r_d r_k B_d B_k"])
            expected = []
            for i in range(1, n):
                full, sparse, both = singleton_words(rows, i)
                self.assertEqual(both[:-1], both[:-1][::-1], (n, i))
                expected.append((i, *peak(full), *peak(sparse), *peak(both)))
            self.assertEqual([tuple(map(int, line.split())) for line in out[2:-3]], expected)
            for j, name, line in zip((1, 3, 5), "RrB", out[-3:]):
                row = max(expected, key=lambda a: Fraction(a[j], a[j+1]))
                label, i, d, k, ratio = line.split()
                self.assertEqual(label, name)
                self.assertEqual((int(i), int(d), int(k)), (row[0], row[j], row[j+1]))
                self.assertAlmostEqual(float(ratio), row[j]/row[j+1])
            if n == 16:
                one = subprocess.check_output(cmd+[str(len(rows)-1), "10"], text=True)
                self.assertEqual(one.splitlines(), [*out[:2], out[11], *out[-3:]])

    def test_visible(self):
        for n in range(2, 19, 2):
            rows = [(n,)+(0,)*(n-1)] + forward_lap(n)
            cmd = [self.exe, "--visible", str(n)]
            out = subprocess.check_output(cmd, text=True).splitlines()
            self.assertEqual(out[:2], [f"lap {len(rows)}", "site E_d E_k G_d G_k D_d D_k"])
            expected = []
            for i in range(1, n):
                marked, gaps, drops = visible_words(rows, i)
                expected.append((i, *peak(marked), *peak(gaps), *peak(drops)))
            self.assertEqual([tuple(map(int, line.split())) for line in out[2:-3]], expected)
            for j, name, line in zip((1, 3, 5), "EGD", out[-3:]):
                row = max(expected, key=lambda a: Fraction(a[j], a[j+1]))
                label, i, d, k, ratio = line.split()
                self.assertEqual(label, name)
                self.assertEqual((int(i), int(d), int(k)), (row[0], row[j], row[j+1]))
                self.assertAlmostEqual(float(ratio), row[j]/row[j+1])
            if n == 18:
                one = subprocess.check_output(cmd+[str(len(rows)-1), "10"], text=True)
                self.assertEqual(one.splitlines()[:3], [*out[:2], out[11]])
                short = subprocess.run(cmd+[str(len(rows)-2)], capture_output=True, check=False)
                self.assertNotEqual(short.returncode, 0)
                self.assertFalse(short.stdout)

    def test_flux(self):
        for n in range(2, 20):
            rows = [(n,)+(0,)*(n-1)] + forward_lap(n)
            cmd = [self.exe, "--flux", str(n)]
            out = subprocess.check_output(cmd, text=True).splitlines()
            self.assertEqual(out[:2], [f"lap {len(rows)}", "site E_d E_k D_d D_k"])
            expected = []
            for i in range(1, n):
                mask, gaps = flux_words(rows, i)
                expected.append((i, *peak(mask), *peak(gaps)))
            self.assertEqual([tuple(map(int, line.split())) for line in out[2:-2]], expected)
            for j, name, line in zip((1, 3), "ED", out[-2:], strict=True):
                row = max(expected, key=lambda a: Fraction(a[j], a[j+1]))
                label, i, d, k, ratio = line.split()
                self.assertEqual(label, name)
                self.assertEqual((int(i), int(d), int(k)), (row[0], row[j], row[j+1]))
                self.assertAlmostEqual(float(ratio), row[j]/row[j+1])

    def test_first_hits(self):
        self.check_first_hits("--first-hits", "WBP", first_hit_words)

    def test_tokens(self):
        self.check_first_hits("--tokens", "ADE", token_words)

    def test_prediction(self):
        self.check_first_hits("--prediction", "FMJUV+", lambda rows, i: token_words(rows, i, True))

    def check_first_hits(self, mode, names, words):
        for n in (2, 8, 13, 14, 15, 17, 19, 21):
            rows = [(n,)+(0,)*(n-1)] + forward_lap(n)
            cmd = [self.exe, mode, str(n)]
            out = subprocess.check_output(cmd, text=True).splitlines()
            header = "site" + "".join(f" {name}_d {name}_k" for name in names)
            self.assertEqual(out[:2], [f"lap {len(rows)}", header])
            expected = []
            for i in range(1, n):
                expected.append((i, *(v for word in words(rows, i) for v in peak(word))))
            count = len(names)
            self.assertEqual([tuple(map(int, line.split())) for line in out[2:-count]], expected)
            for j, name, line in zip(range(1, 2*count, 2), names, out[-count:], strict=True):
                row = max(expected, key=lambda a: Fraction(a[j], a[j+1]))
                label, i, d, k, ratio = line.split()
                self.assertEqual(label, name)
                self.assertEqual((int(i), int(d), int(k)), (row[0], row[j], row[j+1]))
                self.assertAlmostEqual(float(ratio), row[j]/row[j+1])
            if n == 21:
                one = subprocess.check_output(cmd+[str(len(rows)-1), "18"], text=True)
                self.assertEqual(one.splitlines()[:3], [*out[:2], out[19]])
                short = subprocess.run(cmd+[str(len(rows)-2)], capture_output=True, check=False)
                self.assertNotEqual(short.returncode, 0)
                self.assertFalse(short.stdout)

    def test_multiple(self):
        for n in range(2, 19, 2):
            rows = [(n,)+(0,)*(n-1)] + forward_lap(n)
            cmd = [self.exe, "--multiple", str(n)]
            out = subprocess.check_output(cmd, text=True).splitlines()
            self.assertEqual(out[:2], [f"lap {len(rows)}", "site E_d E_k I_d I_k F_d F_k V_d V_k"])
            expected = []
            for i in range(1, n):
                peaks = [peak(word) for word in multiple_words(rows, i)]
                expected.append((i, *(x for pair in peaks for x in pair)))
            self.assertEqual([tuple(map(int, line.split())) for line in out[2:-4]], expected)
            for j, name, line in zip((1, 3, 5, 7), "EIFV", out[-4:], strict=True):
                row = max(expected, key=lambda a: Fraction(a[j], a[j+1]))
                label, i, d, k, ratio = line.split()
                self.assertEqual(label, name)
                self.assertEqual((int(i), int(d), int(k)), (row[0], row[j], row[j+1]))
                self.assertAlmostEqual(float(ratio), row[j]/row[j+1])

    def test_idle(self):
        for n in list(range(1, 21))+[24]:
            rows = [(n,)+(0,)*(n-1)] + forward_lap(n)
            cmd = [self.exe, "--idle", str(n)]
            sites = range(n)
            status = "lap"
            if n == 24:
                cmd.extend(["57", "8"])
                rows, sites, status = rows[:58], [8], "cap"
            out = subprocess.check_output(cmd, text=True).splitlines()
            self.assertEqual(out[0], f"{status} {len(rows)}")
            expected = []
            for i in sites:
                v, t, e, f, k, b = words = [[] for _ in range(6)]
                c = h = 0
                for x in rows:
                    l, s, u = (i > 0 and x[i-1] > 0, x[i] > 0,
                               i+1 < n and x[i+1] > 0)
                    if not (l and s and u):
                        give = x[i] > 1 and not u
                        v.append((s, inverse_sweep(x)[i] > 0, u, s and not u and h > 0, give))
                        if not (s and u):
                            e.append((s, u, give))
                    if s and not u:
                        t.append((l, c, 1+h-c))
                        f.append((l, c))
                        if h:
                            k.append((l, h))
                        if l:
                            b.append(h)
                    if s and u:
                        c += int(not l)
                        h += 1
                    else:
                        h = c = 0
                expected.append((i, *(z for word in words for z in peak(tuple(word)))))
            self.check_six(out, expected, "VTEFKB")

    def check_six(self, out, expected, names):
        self.assertEqual([tuple(map(int, a.split())) for a in out[2:-6]], expected)
        for j, name, line in zip(range(1, 13, 2), names, out[-6:]):
            row = max(expected, key=lambda a: Fraction(a[j], a[j+1]))
            label, i, d, k, ratio = line.split()
            self.assertEqual(label, name)
            self.assertEqual((int(i), int(d), int(k)), (row[0], row[j], row[j+1]))
            self.assertAlmostEqual(float(ratio), row[j]/row[j+1], places=7)

    def test_gaps(self):
        for n in list(range(1, 21))+[24]:
            rows = [(n,)+(0,)*(n-1)] + forward_lap(n)
            cmd = [self.exe, "--gaps", str(n)]
            sites = range(n)
            status = "lap"
            if n == 24:
                cmd.extend(["57", "8"])
                rows, sites, status = rows[:58], [8], "cap"
            out = subprocess.check_output(cmd, text=True).splitlines()
            self.assertEqual(out[0], f"{status} {len(rows)}")
            words = [[[] for _ in range(6)] for i in range(n)]
            for t, x in enumerate(rows):
                occupied = [i for i in range(n) if x[i]] + [n+1]
                y = inverse_sweep(x)
                for i, k in pairwise(occupied):
                    if k == i+1:
                        continue
                    left = i > 0 and x[i-1] > 0
                    give = x[i] > 1
                    move = max(j for j in range(min(n, k)) if y[j])-i
                    before, gains = t, 0
                    while before and i+1 < n and rows[before-1][i] and rows[before-1][i+1]:
                        before -= 1
                        gains += i == 0 or not rows[before][i-1]
                    d, _, r, a, h, _ = words[i]
                    d.append((x[i], left, k, gains, t-before))
                    words[k if k < n else 0][1 if k < n else 5].append(move)
                    r.append((left, give, k))
                    a.append((left, give))
                    h.append((move, k))
            expected = [(i, *(z for word in words[i] for z in peak(tuple(word)))) for i in sites]
            self.check_six(out, expected, "DCRAHW")
            cmd[1] = "--masks"
            out = subprocess.check_output(cmd, text=True).splitlines()
            self.assertEqual(out[0], f"{status} {len(rows)}")
            expected = []
            for i in sites:
                top = (i, -1, 0, 1)
                for k in [*range(i+2, n), n+1]:
                    mask = tuple((m, j == k) for m, j in words[i][4] if j >= k)
                    d, length = peak(mask)
                    if d*top[-1] > length*top[-2]:
                        top = (i, k, d, length)
                expected.append(top)
            self.assertEqual([tuple(map(int, a.split())) for a in out[2:-1]], expected)
            best = max(expected, key=lambda a: Fraction(a[-2], a[-1]))
            label, *values, ratio = out[-1].split()
            self.assertEqual(label, "masks")
            self.assertEqual(tuple(map(int, values)), best)
            self.assertAlmostEqual(float(ratio), best[-2]/best[-1], places=7)
            cmd[1] = "--digits"
            out = subprocess.check_output(cmd, text=True).splitlines()
            self.assertEqual(out[0], f"{status} {len(rows)}")
            expected = []
            for i in sites:
                planes = [[[] for _ in range(5)] for _ in range(max(1, (n-1).bit_length()))]
                for _, l, _, c, g in words[i][0]:
                    carry = int(g > 0)
                    for t, (k, u, r, v, z) in enumerate(planes):
                        bit = ((g-1) >> t) & 1 if g else 0
                        if g:
                            k.append((l, bit))
                        if l:
                            u.append(bit if g else None)
                            if t:
                                r.append(carry)
                            v.append(((c >> t) & 1) + (((g-c) >> t) & 1))
                            z.append(bit+carry)
                            carry = (bit+carry-((c >> t) & 1))//2
                top = []
                for field in zip(*planes):
                    choices = [(-1, 0, 1)] + [(t, *peak(tuple(col))) for t, col in enumerate(field)]
                    top.extend(max(choices, key=lambda a: Fraction(a[-2], a[-1])))
                expected.append((i, *top))
            self.assertEqual([tuple(map(int, a.split())) for a in out[2:-5]], expected)
            for j, name, line in zip(range(1, 16, 3), "KURVW", out[-5:]):
                row = max(expected, key=lambda a: Fraction(a[j+1], a[j+2]))
                label, *values, ratio = line.split()
                self.assertEqual(label, name)
                self.assertEqual(tuple(map(int, values)), (row[0], *row[j:j+3]))
                self.assertAlmostEqual(float(ratio), row[j+1]/row[j+2], places=7)

    def test_level_clocks(self):
        for n in range(1, 21):
            rows = forward_lap(n)
            cmd = [self.exe, "--levels", str(n)]
            out = subprocess.check_output(cmd, text=True).splitlines()
            self.assertEqual(out[0], f"lap {len(rows)}")
            self.assertEqual(out[1], "site height d k")
            expected = []
            for i in range(n):
                base = tuple((x[i] > 0, i+1 < n and x[i+1] > 0) for x in rows)
                expected.append((i, 0, *peak(base)))
                for b in range(1, max((x[i] for x in rows), default=0)+1):
                    word = tuple((x[i] > b, i+1 < n and x[i+1] > 0,
                                  i > 0 and x[i-1] > 0, not rows[t-1][i] if t else i != 0)
                                 for t, x in enumerate(rows) if x[i] >= b)
                    expected.append((i, b, *peak(word)))
            self.assertEqual([tuple(map(int, a.split())) for a in out[2:-1]], expected)
            winner = max(expected, key=lambda a: Fraction(a[2], a[3]))
            label, *values, ratio = out[-1].split()
            self.assertEqual(label, "levels")
            self.assertEqual(tuple(map(int, values)), winner)
            self.assertAlmostEqual(float(ratio), winner[2]/winner[3], places=7)

    def test_split_clocks(self):
        for n in range(1, 21):
            lap = forward_lap(n)
            root = (n,)+(0,)*(n-1)
            for cap in {0, 7, len(lap)}:
                rows = lap[:cap]
                cmd = [self.exe, "--split", str(n), str(cap)]
                out = subprocess.check_output(cmd, text=True).splitlines()
                expected = []
                later = (lap+[root])[1:]
                for i in range(n):
                    inactive = [(x, y) for x, y in zip(rows, later) if not x[i]]
                    left = tuple((bool(y[i]), bool(i and x[i-1]), bool(i and y[i-1]))
                                 for x, y in inactive)
                    right = tuple((bool(y[i]), bool(i+1 < n and x[i+1])) for x, y in inactive)
                    expected.extend([(i, -1, *peak(left)), (i, 0, *peak(right))])
                    for b in range(1, max((x[i] for x in rows), default=0)+1):
                        word = tuple((x[i] > b, i+1 < n and x[i+1] > 0,
                                      i > 0 and x[i-1] > 0, not rows[t-1][i] if t else i != 0)
                                     for t, x in enumerate(rows) if x[i] >= b)
                        expected.append((i, b, *peak(word)))
                self.assertEqual([tuple(map(int, a.split())) for a in out[2:-1]], expected)
                winner = max(expected, key=lambda a: Fraction(a[2], a[3]))
                label, *values, ratio = out[-1].split()
                self.assertEqual(label, "split")
                self.assertEqual(tuple(map(int, values)), winner)
                self.assertAlmostEqual(float(ratio), winner[2]/winner[3], places=7)

    def test_rank_visits(self):
        from test_rank_history import trace

        for mode in ("ranks", "close", "before", "arcs", "blanks"):
            for n in range(1, 21):
                length = len(forward_lap(n))
                for cap, rank in ((0, None), (11, n), (length, None)):
                    steps = min(cap, length)
                    cmd = [self.exe, "--"+mode, str(n), str(cap)]
                    if rank:
                        cmd.append(str(rank))
                    out = subprocess.check_output(cmd, text=True).splitlines()
                    status = "lap" if steps == length else "cap"
                    header = "rank position d k"
                    labels = [mode]
                    if mode in ("arcs", "blanks"):
                        header = "rank position visit_d visit_k arc_d arc_k"
                        labels = ["visits", mode]
                    self.assertEqual(out[:2], [f"{status} {steps}", header])
                    _, records = trace(n, steps, "both" if mode == "ranks" else mode)
                    expected = []
                    for key, stack in sorted(records.items()):
                        if len(key) != 2 or rank and rank != key[0]+1:
                            continue
                        i, j = key
                        row = (i+1, j, *peak(tuple(stack)))
                        if mode in ("arcs", "blanks"):
                            row += peak(tuple(records.get((i, j, "arc"), ())))
                        expected.append(row)
                    self.assertEqual([tuple(map(int, a.split())) for a in out[2:-len(labels)]], expected)
                    for pos, name, line in zip((2, 4), labels, out[-len(labels):]):
                        choices = [(a[0], a[1], a[pos], a[pos+1]) for a in expected if a[pos]]
                        winner = max(choices, key=lambda a: Fraction(a[2], a[3]),
                                     default=(rank or 1, 0, 0, 1))
                        label, *values, ratio = line.split()
                        self.assertEqual(label, name)
                        self.assertEqual(tuple(map(int, values)), winner)
                        self.assertAlmostEqual(float(ratio), winner[2]/winner[3], places=7)

    def test_profile_visits(self):
        from test_carry_return_profiles import trace

        self.compare_profiles(trace, "profiles")

    def test_wall(self):
        from carry_return_stars import CENTER, FALL, RESUME
        from rank_history import D, F, J, U
        from test_carry_return_histograms import trace as histograms
        from test_carry_return_stars import trace as active
        from test_carry_return_stills import trace as movements

        def project(c, sampled):
            if not c.block:
                return c.idle, 0, F, F, F, c.first
            parts = dict(c.block)
            center = parts.get(CENTER)
            up = center.size() if center else 0
            starts_up = center and center.kind == RESUME
            v = center.first if starts_up else next(v for v, p in c.block if p.kind == FALL)
            child = F if v not in parts else D if parts[v].first == CENTER else J
            opening = U if starts_up else child
            end = parts.get(c.branch-int(sampled))
            last = D if c.right else J if end and end.last != CENTER else U
            return c.idle, up, opening, child, last, c.first

        for n in range(1, 16):
            words = None
            for samples in ((), range(0, n, 3), range(n)):
                for trace in (active, movements, histograms):
                    path, data = trace(n, samples)
                    step = {}
                    for i in range(1, n):
                        v = (0,)*(1+sum(j > i for j in samples))
                        key = (i, v) if trace == active else (i, v, 0)
                        step[i] = [project(c, i+1 in samples) for c in data.get(key, ())]
                    if words is None:
                        words = step
                    self.assertEqual(step, words)
            length = len(path)-2
            # Full-lap reversal pairs the opening and closing strokes.
            # The last gap vanishes and all preceding gap bits form a
            # palindrome. The middle dwell corrects the half-lap count.
            for i in range(1, n-1):
                gs = [part[4] == D for part in words[i]]
                # The inverse site-flow transducer sees only one pile
                # and the support of its right neighbor.
                mass, reverse_bits = n, []
                for p in reversed(path[1:]):
                    x = p.count(i-1)
                    flow = x*(i not in p)-int(x > 0)
                    if mass > i and mass-flow == i:
                        reverse_bits.append(flow == 1)
                    mass -= flow
                self.assertEqual(reverse_bits, gs[::-1])
                self.assertFalse(gs[-1])
                self.assertEqual(gs[:-1], gs[:-1][::-1])
                m, odd = divmod(len(gs), 2)
                u = [part[1] for part in words[i]]
                self.assertEqual(len(words[i+1]), 2*sum(u[:m])+gs[m-1]+odd*u[m])
                if i == n-2 and odd:
                    self.assertEqual((length+1) % 2, 0)
                    self.assertEqual(2*u[m], words[i][m][0]+1)
            if n > 1 and (length+1) % 2 == 0:
                self.assertEqual(len(words[n-1]) % 2, path[(length+1)//2][-1] == n-1)
            for cap, rank in ((0, None), (11, n//2+1), (length, None)):
                cmd = [self.exe, "--wall", str(n), str(cap)]
                if rank:
                    cmd.append(str(rank))
                out = subprocess.check_output(cmd, text=True).splitlines()
                steps = min(cap, length)
                status = "lap" if length == steps else "cap"
                self.assertEqual(out[:2], [f"{status} {steps}", "rank visits d k bit_d bit_k"])
                maximum = bit_max = Fraction(0)
                for i, line in zip([rank-1] if rank else range(n), out[2:-2], strict=True):
                    bits = tuple(i+1 < n and p[i+1] == i+1 for t, p in enumerate(path[:steps])
                                 if p[i] == i and path[t+1][i] == i-1)
                    k = len(bits)
                    d, size = peak(tuple(words.get(i, [])[:k]))
                    a, b = peak(bits)
                    self.assertEqual(tuple(map(int, line.split())), (i+1, k, d, size, a, b))
                    maximum = max(maximum, Fraction(d, size))
                    bit_max = max(bit_max, Fraction(a, b))
                for name, best, line in zip(("wall", "gap"), (maximum, bit_max), out[-2:]):
                    label, _, d, k, ratio = line.split()
                    self.assertEqual(label, name)
                    self.assertEqual(Fraction(int(d), int(k)), best)
                    self.assertAlmostEqual(float(ratio), float(best))

    def test_active_profiles(self):
        from test_carry_return_stars import trace

        self.compare_profiles(trace, "stars")

    def test_movements(self):
        from test_carry_return_stills import trace

        self.compare_movements(trace, "stills")

    def test_histograms(self):
        from test_carry_return_histograms import trace

        self.compare_movements(trace, "histograms")

    def compare_movements(self, trace, mode):
        from rank_history import D
        from test_carry_return_profiles import label

        detached = mode == "histograms"
        names = [mode, "thresholds"] + (["groups"] if detached else [])
        header = "rank nodes position d k levels position d k"
        if detached:
            header += " groups position d k"
        for n in range(1, 16):
            for step in (0, 1, 3):
                samples = range(0, n, step) if step else ()
                path, records = trace(n, samples)
                length = len(path)-2
                for cap, rank in ((0, None), (11, n//2+1), (length, None)):
                    steps = min(cap, length)
                    cmd = [self.exe, "--"+mode, str(n), str(step), str(cap)]
                    if rank:
                        cmd.append(str(rank))
                    out = subprocess.check_output(cmd, text=True).splitlines()
                    status = "lap" if length == steps else "cap"
                    self.assertEqual(out[:2], [f"{status} {steps}", header])
                    total = 0
                    maxima = [Fraction(0)]*len(names)
                    for line, i in zip(out[2:-1-len(names)], [rank-1] if rank else range(n), strict=True):
                        counts = {}
                        run = 0
                        for t, p in enumerate(path[:steps]):
                            if path[t+1][i] == p[i]:
                                run += int(i > 0 and p[i] == path[t+1][i-1])
                                continue
                            v = label(p, i, samples)
                            for q in range(run+1):
                                counts[v, q] = counts.get((v, q), 0)+1
                            run = 0
                        if detached and i > 1:
                            for (v, q), size in list(counts.items()):
                                if not q:
                                    heads = sum(c.first and bool(c.tag or c.move == D)
                                                for c in records[i, v, 0][:size])
                                    if heads > 1:
                                        counts[v, -1] = heads-1
                        j, *fields = map(int, line.split())
                        self.assertEqual(j, i+1)
                        total += len(counts)
                        for h in range(len(names)):
                            results = [(i-v[0], *peak(tuple(records[i, v, q][:k])))
                                       for (v, q), k in counts.items() if (2 if q < 0 else bool(q)) == h]
                            size, position, d, k = fields[4*h:4*h+4]
                            self.assertEqual(size, len(results))
                            self.assertIn((position, d, k), results or [(-1, 0, 1)])
                            best = max((Fraction(a, b) for _, a, b in results), default=0)
                            self.assertEqual(Fraction(d, k), best)
                            maxima[h] = max(maxima[h], best)
                    self.assertEqual(out[-1-len(names)], f"words {total}")
                    for name, best, line in zip(names, maxima, out[-len(names):]):
                        label_mode, _, _, d, k, ratio = line.split()
                        self.assertEqual(label_mode, name)
                        self.assertEqual(Fraction(int(d), int(k)), best)
                        self.assertAlmostEqual(float(ratio), float(best))

    def compare_profiles(self, trace, mode):
        from test_carry_return_profiles import label

        for n in range(1, 16):
            for step in (0, 1, 3):
                samples = range(0, n, step) if step else ()
                path, records = trace(n, samples)
                length = len(path)-2
                for cap, rank in ((0, None), (11, n), (length, None)):
                    steps = min(cap, length)
                    cmd = [self.exe, "--"+mode, str(n), str(step), str(cap)]
                    if rank:
                        cmd.append(str(rank))
                    out = subprocess.check_output(cmd, text=True).splitlines()
                    status = "lap" if length == steps else "cap"
                    self.assertEqual(out[:2], [f"{status} {steps}", "rank nodes position d k"])
                    total = 0
                    maximum = Fraction(0)
                    for line, i in zip(out[2:-2], [rank-1] if rank else range(n), strict=True):
                        counts = {}
                        for t, p in enumerate(path[:steps]):
                            if mode == "stars" and (not i or p[i]-path[t+1][i-1] > 1):
                                continue
                            v = label(p, i, samples)
                            counts[v] = counts.get(v, 0)+1
                        results = {(i-v[0], *peak(tuple(records[i, v][:k])))
                                   for v, k in counts.items()} or {(-1, 0, 1)}
                        j, nodes, position, d, k = map(int, line.split())
                        self.assertEqual((j, nodes), (i+1, len(counts)))
                        self.assertIn((position, d, k), results)
                        self.assertEqual(Fraction(d, k), max(Fraction(a, b) for _, a, b in results))
                        total += nodes
                        maximum = max(maximum, Fraction(d, k))
                    self.assertEqual(out[-2], f"nodes {total}")
                    name, _, _, d, k, ratio = out[-1].split()
                    self.assertEqual(name, mode)
                    self.assertEqual(Fraction(int(d), int(k)), maximum)
                    self.assertAlmostEqual(float(ratio), float(maximum))

    def test_path_visits(self):
        from path_history import sweep as scan

        for n in range(1, 21):
            length = len(forward_lap(n))
            for cap, index in ((0, None), (6, n), (11, 2*n), (length, None)):
                cmd = [self.exe, "--paths", str(n), str(cap)]
                if index:
                    cmd.append(str(index))
                out = subprocess.check_output(cmd, text=True).splitlines()
                steps = min(cap, length)
                status = "lap" if length == steps else "cap"
                self.assertEqual(out[:2], [f"{status} {steps}", "index ones d k"])
                bits = (1,)*n+(0,)*n
                records = {}
                for _ in range(steps):
                    bits, tiles = scan(bits)
                    for key, code in tiles.items():
                        records.setdefault(key, []).append(code)
                expected = [(i, j, *peak(tuple(stack))) for (i, j), stack in sorted(records.items())
                            if not index or i == index]
                self.assertEqual([tuple(map(int, a.split())) for a in out[2:-1]], expected)
                winner = max(expected, key=lambda a: Fraction(a[2], a[3]),
                             default=(index or 1, 0, 0, 1))
                label, *values, ratio = out[-1].split()
                self.assertEqual(label, "paths")
                self.assertEqual(tuple(map(int, values)), winner)
                self.assertAlmostEqual(float(ratio), winner[2]/winner[3], places=7)

    def test_active_gates(self):
        from carry_return_branches import events as branches
        from mass_kernel_events import events
        from mass_kernel_positions import events as positions

        for mode, scan, labels in (("gates", events, ("left", "right", "gate")),
                                   ("active", positions, ("site", "edge", "source")),
                                   ("branches", branches, ("depart", "edge", "source", "arrive",
                                                           "parent", "gap", "direct"))):
            fields = len(labels)
            for n in range(2, 16):
                length = len(forward_lap(n))
                for cap, cut in ((0, None), (6, n-1), (length, None)):
                    cmd = [self.exe, "--"+mode, str(n), str(cap)]
                    if cut:
                        cmd.append(str(cut))
                    out = subprocess.check_output(cmd, text=True).splitlines()
                    steps = min(cap, length)
                    status = "lap" if length == steps else "cap"
                    header = "cut position"+"".join(f" {k}_d {k}_k" for k in labels)
                    self.assertEqual(out[:2], [f"{status} {steps}", header])
                    row, records, ids = (0,)*n, {}, {}
                    for _ in range(steps):
                        row, emitted = scan(row)
                        for (i, t, *z), letter in emitted.items():
                            if not cut or i == cut:
                                word = records.setdefault((i, z[0] if z else 0), [[] for _ in labels])[t]
                                word.append(ids.setdefault(letter, len(ids)))
                    expected = [(i, z, *(v for s in words for v in peak(tuple(s))))
                                for (i, z), words in sorted(records.items())]
                    self.assertEqual([tuple(map(int, a.split())) for a in out[2:-fields]], expected)
                    for pos, name, line in zip(range(2, 2+2*fields, 2), labels, out[-fields:]):
                        choices = [(a[0], a[1], a[pos], a[pos+1]) for a in expected if a[pos]]
                        winner = max(choices, key=lambda a: Fraction(a[2], a[3]),
                                     default=(cut or 1, 0, 0, 1))
                        label, *values, ratio = line.split()
                        self.assertEqual(label, name)
                        self.assertEqual(tuple(map(int, values)), winner)
                        self.assertAlmostEqual(float(ratio), winner[2]/winner[3], places=7)

    def test_routes(self):
        from collections import defaultdict

        from carry_return_routes import FROM, LEFT, RIGHT, TO, routed_events
        from mass_kernel_events import events

        names = ("left", "right", "gate", "in", "out", "near", "forward", "back")
        for n in range(2, 14):
            lap = len(forward_lap(n))
            for cap, cut in ((0, None), (6, n-1), (lap, None)):
                cmd = [self.exe, "--routes", str(n), str(cap)]
                if cut:
                    cmd.append(str(cut))
                lines = subprocess.check_output(cmd, text=True).splitlines()
                status = "lap" if cap >= lap else "cap"
                header = "cut"+"".join(f" {k}_threshold {k}_d {k}_k" for k in names)
                self.assertEqual(lines[:2], [f"{status} {min(cap, lap)}", header])
                row = (0,)*n
                records = defaultdict(list)
                for _ in range(min(cap, lap)):
                    after, old = events(row)
                    row, new = routed_events(row)
                    self.assertEqual(row, after)
                    for (i, t), e in old.items():
                        records[i, t, 0].append(e)
                    for (i, t, *z), e in new.items():
                        if t in (LEFT, RIGHT):
                            records[i, 3+t, 0].append(e)
                        elif t == TO and z[0] == i+1:
                            records[i, 5, 0].append(e)
                        else:
                            records[i, 6+(t == FROM), z[0]].append(e)
                expected = []
                choose = lambda v: Fraction(v[-2], v[-1])
                for i in ([cut] if cut else range(1, n)):
                    scores = []
                    for t in range(8):
                        choices = [(z, *peak(tuple(w))) for (j, label, z), w in sorted(records.items())
                                   if i == j and t == label]
                        scores.extend(max(choices, key=choose, default=(0, 0, 1)))
                    expected.append((i, *scores))
                self.assertEqual([tuple(map(int, a.split())) for a in lines[2:-8]], expected)
                for t, line in enumerate(lines[-8:]):
                    label, *values, ratio = line.split()
                    best = max(((a[0], *a[1+3*t:4+3*t]) for a in expected), key=choose)
                    self.assertEqual(label, names[t])
                    self.assertEqual(tuple(map(int, values)), best)
                    self.assertAlmostEqual(float(ratio), float(choose(best)), places=7)

    def test_validation(self):
        for args in ([], ["0"], ["32769"], ["17", "-1"], ["5", "3", "5"],
                     ["--profiles", "2"], ["--profiles", "2", "-1"],
                     ["2x"], ["2", "2147483647"], ["--ranks", "2", "1", "0"],
                     ["--ranks", "2", "1", "3"], ["--paths", "2", "1", "5"],
                     ["--paths", "2", "1", "0"], ["--gates", "1"],
                     ["--routes", "1"], ["--gates", "5", "1", "0"], ["--active", "5", "3", "5"],
                     ["--positive", "1"], ["--positive", "7"],
                     ["--singletons", "3"], ["--singletons", "16", "464"],
                     ["--singletons", "8", "29", "0"],
                     ["--visible", "7"], ["--visible", "8", "29", "0"],
                     ["--multiple", "7"], ["--multiple", "8", "29", "0"],
                     ["--multiple", "8", "28"], ["--flux", "9", "2"], ["--flux", "9", "99", "0"],
                     ["--first-hits", "1"], ["--first-hits", "9", "99", "0"]):
            status = subprocess.run([self.exe, *args], capture_output=True, check=False)
            self.assertNotEqual(status.returncode, 0)

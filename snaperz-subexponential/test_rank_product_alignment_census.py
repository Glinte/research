"""Verify aligned component scales by exhaustive shifts and independent sweeps."""

import itertools
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path
from random import Random
from runpy import run_path

packed = run_path(str(Path(__file__).with_name("rank-flux-multi.py")))


def components(word, scale):
    n = len(word)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            i = parent[i]
        return i

    for d in range(1, (n - 1) // (2 * scale + 1) + 1):
        radius = scale * d
        for i in range(radius, n - radius - d):
            if (
                word[i - radius : i + radius + 1]
                == word[i + d - radius : i + d + radius + 1]
            ):
                parent[find(i)] = find(i + d)
    return list(map(find, range(n)))


def least(word, a, b):
    for scale in itertools.count(1):
        groups = {}
        roots = components(word, scale)
        for t, i in enumerate(roots):
            x, y = groups.setdefault(i, (set(), set()))
            x.add(a[t])
            y.add(b[t])
        if all(len(x) == 1 or len(y) == 1 for x, y in groups.values()):
            return scale


def histories(columns, j, modulus):
    data = list(packed["events"](*columns[j - 1 : j + 2]))
    keys = [(e.visible, e.long, i % modulus) for i, e in enumerate(data)]
    a = [e.a for e in data]
    b = [e.i if e.visible[2:] == (1, 1) else 1 for e in data]
    return keys, a, b


def window_histories(columns, j, modulus, mode):
    left, site, right = columns[j - 1 : j + 2]
    data = packed["events"](left, site, right)
    keys, a, b = [], [], []
    tick = 0
    last_long = None
    reflected = mode.startswith("--reflected")
    for i, event in enumerate(data):
        m, z, u, transfer = event.visible
        start = tick + z
        hidden = any(site[tick:start])
        tick = start + m
        other = event.a + site[start]
        if reflected:
            m, other = other, m
        if m > 1:
            Z = -1 if last_long is None else z + last_long
            last_long = 0
        else:
            Z = -2
            if last_long is not None:
                last_long += z + 1
        keys.append((m, z, other > 1, Z, i % modulus))
        if mode.endswith("gaps"):
            a.append(hidden)
            b.append(u)
        else:
            a.append(event.a)
            b.append(event.i if u and transfer else 1)
    return keys, a, b


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class ProductCensus(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = Path(tmp.name) / "census"
        src = Path(__file__).with_name("rank_product_alignment_census.cpp")
        subprocess.run(["g++", "-std=c++17", "-O3", src, "-o", cls.exe], check=True)

    def test_scales(self):
        random = Random(1073)
        trials = []
        for n in range(1, 10):
            for word in itertools.product("ab", repeat=n):
                trials.append(
                    (
                        "".join(word),
                        "".join(random.choices("ABCD", k=n)),
                        "".join(random.choices("01", k=n)),
                    )
                )
        for n in (30, 60, 90):
            for d in (1, 2, 3, 7, 11):
                word = "".join(random.choices("xyz", k=d)) * n
                for _ in range(3):
                    a, b = [["0"] * n for _ in range(2)]
                    a[random.randrange(n)] = b[random.randrange(n)] = "1"
                    trials.append((word[:n], "".join(a), "".join(b)))
                    t = random.randrange(n)
                    word = word[:t] + "w" + word[t + 1 :]
        # Neither edge of the three-center component changes both fields.
        trials.append(("xxxxx", "00011", "00111"))
        lines = "".join(" ".join(trial) + "\n" for trial in trials)
        out = subprocess.check_output([self.exe, "--words"], input=lines, text=True)
        for (word, a, b), line in zip(trials, out.splitlines(), strict=True):
            scale, i, j, d = map(int, line.split())
            self.assertEqual(scale, least(word, a, b), (word, a, b))
            if scale > 1:
                roots = components(word, scale - 1)
                self.assertEqual(roots[i], roots[j])
                self.assertNotEqual(a[i], a[j])
                self.assertNotEqual(b[i], b[j])
                self.assertGreater(d, 0)
        self.assertEqual((scale, abs(i - j), d), (2, 2, 1))

    def test_packed(self):
        widths = range(1, 22)
        for modulus in (1, 2):
            out = subprocess.check_output(
                [self.exe, "--modulus", str(modulus), *map(str, widths)], text=True
            )
            for n, line in zip(widths, out.splitlines(), strict=True):
                rows = packed["reference"]["lap"](n)
                columns = [bytes(c) for c in zip(*rows, strict=True)] + [
                    bytes(len(rows))
                ]
                data = [histories(columns, j, modulus) for j in range(1, n)]
                width, p, count, _, scale, *_ = map(int, line.split())
                self.assertEqual(
                    (width, p, count), (n, len(rows), sum(len(s) for s, _, _ in data))
                )
                self.assertEqual(scale, max((least(*site) for site in data), default=1))

    def test_packed_witness(self):
        line = subprocess.check_output([self.exe, "35"], text=True)
        n, p, count, j, scale, i, k, d, t, u = map(int, line.split())
        self.assertEqual((n, p, count, j, scale, d), (35, 201661, 667461, 23, 2, 1))
        rows = packed["reference"]["lap"](35)
        columns = [bytes(c) for c in zip(*rows, strict=True)]
        word, a, b = histories(columns, j, 1)
        self.assertEqual(abs(i - k), 1)
        self.assertEqual(word[i - 1 : i + 2], word[k - 1 : k + 2])
        self.assertNotEqual(a[i], a[k])
        self.assertNotEqual(b[i], b[k])
        births = [
            s
            for s, row in enumerate(rows)
            if not rows[s - 1][j] and (row[j] > 1 or row[j] and row[j + 1])
        ]
        self.assertEqual((t, u), (births[i], births[k]))

    def test_windows(self):
        for mode in ("--amounts", "--gaps", "--reflected-amounts", "--reflected-gaps"):
            widths = range(2, 20)
            result = subprocess.check_output(
                [self.exe, mode, "--modulus", "2", *map(str, widths)], text=True
            )
            for n, line in zip(widths, result.splitlines(), strict=True):
                rows = packed["reference"]["lap"](n)
                columns = [bytes(c) for c in zip(*rows, strict=True)] + [
                    bytes(len(rows))
                ]
                data = [window_histories(columns, j, 2, mode) for j in range(1, n)]
                width, p, count, _, scale, *_ = map(int, line.split())
                self.assertEqual(
                    (width, p, count), (n, len(rows), sum(len(x[0]) for x in data))
                )
                self.assertEqual(scale, max(least(*site) for site in data))

    def test_changing_direction(self):
        for mode, scales in (("--amounts", [1, 2]), ("--reflected-amounts", [2, 1])):
            lines = subprocess.check_output(
                [self.exe, mode, "36", "40"], text=True
            ).splitlines()
            for n, line, expected in zip((36, 40), lines, scales, strict=True):
                _, _, _, j, scale, i, k, shift, *_ = map(int, line.split())
                self.assertEqual(scale, expected)
                if scale == 1:
                    continue
                rows = packed["reference"]["lap"](n)
                columns = [bytes(c) for c in zip(*rows, strict=True)]
                word, a, b = window_histories(columns, j, 1, mode)
                self.assertEqual(abs(i - k), shift)
                self.assertEqual(
                    word[i - shift : i + shift + 1], word[k - shift : k + shift + 1]
                )
                self.assertNotEqual(a[i], a[k])
                self.assertNotEqual(b[i], b[k])

"""Literal checks for the one-site transfer and its hidden split masks."""

from collections import Counter, defaultdict
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import snaperz
from local_history import inverse, messages
from rank_history import F, sweep


def lap(n):
    rows = [(n,) + (0,)*(n-1)]
    while (x := inverse(rows[-1])) != rows[0]:
        rows.append(x)
    return rows


def factors(word):
    best = (0, 1)
    for k in range(1, len(word)+1):
        d = len({word[a:a+k] for a in range(len(word)+1-k)})
        if d*best[1] > best[0]*k:
            best = d, k
    return best


def context(word, start, length):
    return tuple(word[j % len(word)] for j in range(start, start+length))


def long_cost(records):
    """Keep earlier unmatched runs and compare both ends by literal slices."""
    active = []
    removed = 0
    for record in sorted(records, key=lambda x: -len(x[2])):
        match = None
        for side in (0, 1):
            step = 1 if not side else -1
            word = record[2][::step]
            candidates = [(u[2][::step], j) for j, u in enumerate(active)
                          if u[side] == record[side]]
            bad = [v for v in candidates if v[0][:len(word)] != word]
            if bad:
                match = (min(bad) if min(bad) == min(candidates) else max(bad))[1]
                break
        if match is None:
            active.append(record)
        else:
            del active[match]
            removed += 2
    best = (0, 1)
    for k in range(1, max((len(x[2]) for x in records), default=0)+1):
        d = len({v[a:a+k] for _, _, v in records for a in range(len(v)+1-k)})
        if d*best[1] > best[0]*k:
            best = d, k
    return removed, *best


def census(rows, radius, modulus=1):
    words = list(zip(*map(messages, rows)))
    yield "head", len(rows), *factors(words[0])
    for i in range(1, len(words)-1):
        left = words[i-1]
        groups = defaultdict(Counter)
        records = []
        intervals = long = ticks = 0
        a = 0
        while a < len(left):
            if left[a] != 1:
                a += 1
                continue
            b = a+1
            while b < len(left) and left[b] == 1:
                b += 1
            intervals += 1
            profile = tuple(not row[i+1] for row in rows[a:b])
            before = context(left, a-radius, radius), a % modulus
            after = context(left, b, radius), (b-1) % modulus
            if b-a > radius:
                long += 1
                ticks += b-a
                records.append((before, after, profile))
            else:
                key = b-a, before, after
                groups[key][profile] += 1
            a = b
        errors = sum(sum(c.values())-max(c.values()) for c in groups.values())
        yield i, intervals, left.count(1), long, ticks, errors, *long_cost(records)


def decode(left, marks, n):
    """Use n earlier ticks, one following support and only the 01 marks."""
    pile = None
    outputs = []
    for t, code in enumerate(left[:-1]):
        prev, s = divmod(code, 2)
        if s:
            u = left[t+1] % 2 if prev else 1-marks[t]
            if t >= n:
                outputs.append(2*pile+u)
            if not u:
                pile = 1-int(prev > 0)
            elif pile is not None:
                pile += int(not prev)
        else:
            if t >= n:
                outputs.append(None)
            pile = max(0, prev-1)
    if all(c is None for c in outputs):
        return None
    for j in range(len(outputs)):
        if outputs[j] is None:
            if j and outputs[j-1] is not None:
                outputs[j] = int(outputs[j-1] >= 4) if outputs[j-1] >= 2 else outputs[j-1]
        elif j and outputs[j-1] is None:
            outputs[:j] = [outputs[j] % 2]*j
    return tuple(outputs)


class TransferTests(unittest.TestCase):
    def test_isolation_and_split(self):
        for n in range(1, 10):
            for x in snaperz.states(n):
                y = snaperz.sweep(x)
                positions = tuple(i for i, count in enumerate(x) for _ in range(count))
                _, letters = sweep(positions)
                actual = {(rank, i): rank == n-1 or v.right > 0
                          for (rank, i), v in letters.items() if rank and v.move == F}
                expected = {}
                for i in range(1, n):
                    if y[i-1] or not y[i]:
                        continue
                    expected[sum(y[:i]), i] = i == n-1 or not y[i+1]
                    surplus = 0
                    end = i
                    while end < n and surplus+y[end] >= 1:
                        surplus += y[end]-1
                        end += 1
                    self.assertEqual(surplus, 0)
                    self.assertEqual(inverse(y[i:end]), x[i:end])
                    if end < n:
                        self.assertEqual(x[end], 0)
                self.assertEqual(expected, actual)

    def test_local_reconstruction(self):
        for n in range(3, 20):
            rows = lap(n)
            words = list(zip(*map(messages, rows)))
            for i in range(1, n-1):
                for a in range(len(rows)):
                    length = 1+a % n
                    left = context(words[i-1], a-n, n+length+1)
                    actual = context(words[i], a, length)
                    marks = {j: int(not rows[(a-n+j) % len(rows)][i+1])
                             for j, c in enumerate(left) if c == 1}
                    expected = decode(left, marks, n)
                    if expected is None:
                        self.assertTrue(len(set(actual)) == 1 and actual[0] < 2)
                    else:
                        self.assertEqual(expected, actual)


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class CensusTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = Path(tmp.name)/"transfer"
        src = Path(__file__).with_name("rank_factor_transfer.cpp")
        subprocess.run(["g++", "-std=c++17", "-O3", src, "-o", cls.exe], check=True)

    def test_census(self):
        for n in range(1, 17):
            rows = lap(n)
            for radius in (0, 3, n, len(rows)+3):
                result = subprocess.check_output(
                    [self.exe, str(n), str(radius), str(len(rows))], text=True)
                expected = "".join(" ".join(map(str, row))+"\n" for row in census(rows, radius))
                self.assertEqual(result, expected, (n, radius))

    def test_cap(self):
        result = subprocess.run([self.exe, "16", "16", "465"], capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(result.stdout)
        self.assertIn(b"cap reached", result.stderr)

    def test_phase(self):
        for n in (10, 13, 16):
            rows = lap(n)
            for radius in (0, 3, n):
                for modulus in (3, 4, len(rows)+1):
                    result = subprocess.check_output(
                        [self.exe, str(n), str(radius), str(len(rows)), str(modulus)],
                        text=True)
                    expected = "".join(" ".join(map(str, row))+"\n"
                                       for row in census(rows, radius, modulus))
                    self.assertEqual(result, expected, (n, radius, modulus))
        invalid = subprocess.run([self.exe, "16", "3", "1000", "0"], capture_output=True)
        self.assertNotEqual(invalid.returncode, 0)
        self.assertIn(b"positive modulus", invalid.stderr)


if __name__ == "__main__":
    unittest.main()

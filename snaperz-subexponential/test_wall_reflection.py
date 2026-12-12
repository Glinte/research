import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from eroding_prefix import erase_step
from reflection_bridge import contact_reflection_diagonal as reflect
from snaperz import sweep
from wall_reflection import PILE, approach, check, mirror, record, report, solve, source
from wall_wait import check_trace, read_trace

HERE = Path(__file__).parent


class WallSourceTests(unittest.TestCase):
    def test_short_approach(self):
        for h in (8, 23, 25, 32, 24.0):
            with self.assertRaises(ValueError):
                source(h)
        for h in range(24, 185, 16):
            z = source(h)
            y, x = approach(h)
            self.assertEqual(reflect(z), z)
            self.assertEqual(y[-1], 1)
            for _ in range(13):
                y = sweep(y)
                self.assertEqual(y[-1], 0)
            self.assertEqual(x, y)
            self.assertEqual(x[:-8], (2, 0, 4, 0, 0, 1, 1, 0, 2, 0, 2, 0, 2, 1, 1, 0)
                             *((h-8)//16))
            self.assertEqual(x[-8:], (2, 1, 1, 1, 3, 0, 0, 0))

    def test_small_constants(self):
        for h, stop, hits in [(8, 30, [16, 30]), (16, 436, [436])]:
            x = (1,)*h
            seen = []
            for t in range(1, stop+1):
                x = sweep(x)
                if x[-1]:
                    seen.append(t)
                if t == 435:
                    self.assertEqual(x, approach(24)[1][:16])
            self.assertEqual(hits, seen)
            if h == 8:
                self.assertEqual(x, (1,)*8)
        x = (3,)+(1,)*5+(0, 0)
        self.assertEqual(sweep(sweep(x)), (1,)*8)
        deletions = []
        for i in range(1, 12):
            y = erase_step(x)
            if len(y) < len(x):
                deletions.append(i)
            x = y
        self.assertEqual(deletions, [2, 3, 4, 5, 8, 9, 10, 11])
        self.assertEqual(x, ())

    def test_erasure(self):
        for h, duration in [(56, 2377), (120, 439891)]:
            x = source(h)
            for _ in range(duration-1):
                x = erase_step(x)
            self.assertEqual(x, (1,))
            self.assertEqual(erase_step(x), ())

    def test_archive_geometry(self):
        # The two command-line checks in wall-reflection.md replay the long scans.
        h, a, rows = read_trace(HERE/"results"/"wall-wait-120.jsonl")
        self.assertEqual((h, a, len(rows)), (120, PILE, 46))
        self.assertEqual(rows[22][0], 185618509851)
        self.assertEqual(mirror(h, rows[:23]), rows)
        self.assertEqual(rows[-1][0], 371237019715)
        result = report(h, approach(h)[0], rows[-1][0]+13, rows[-1][1])
        self.assertEqual((result["last"], result["period"], result["visits"]),
                         (371237020149, 371237020808, 58))


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class WallReflectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(directory.cleanup)
        cls.exe = Path(directory.name)/"events"
        cls.path = Path(directory.name)/"wait.jsonl"
        subprocess.run(["g++", "-std=c++17", "-O3", HERE/"event_clock.cpp", "-o", cls.exe],
                       check=True)

    def test_positive_and_negative_period_tests(self):
        for h, gap in [(24, 52), (40, 100), (56, 2843240), (72, 100), (88, 10384), (104, 100)]:
            answer = solve(self.exe, h)
            self.assertEqual(answer, solve(self.exe, h, parity=True))
            self.assertEqual((answer["gap"], answer["wait"], answer["last"]),
                             (gap, gap-13, gap+421))
            if h == 56:
                self.assertEqual((answer["period"], answer["visits"]), (2844192, 58))
                self.assertEqual(answer["scanned"], gap//2)
            else:
                self.assertIsNone(answer["period"])
                self.assertIsNone(answer["visits"])

    def test_two_replays(self):
        for block in (500000, 1421607, 3000000):
            run = record(self.path, self.exe, 56, 1421607, block=block)
            self.assertEqual(run.last, 2843661)
            self.assertEqual(run, check_trace(self.path, self.exe, jobs=3))
            result = check(self.path, self.exe, jobs=2)
            self.assertEqual(result["scanned"], 1421607)
            expected = solve(self.exe, 56)
            self.assertEqual(result, {**expected, "scanned": 1421607})

    def test_invalid_certificates(self):
        for m in (0, 1421606, 1421608, 2843227):
            with self.assertRaises(ValueError):
                record(self.path, self.exe, 56, m)
        record(self.path, self.exe, 56, 1421607, block=500000)
        original = self.path.read_text().splitlines()
        for i in (0, 2, 4, -2, -1):
            saved = list(map(json.loads, original))
            if i == 0:
                saved[i]["pile"] += 1
            elif i == 2:
                # The timestamps are still mirrored but lie about a forward block.
                saved[i][0] += 1
                saved[-3][0] -= 1
            elif i == 4:
                saved[i][1] = saved[1][1]
            else:
                saved[i][0] += 1
            self.path.write_text("".join(json.dumps(line)+"\n" for line in saved))
            with self.assertRaises(ValueError):
                check(self.path, self.exe)

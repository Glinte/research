import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from defect_front import front
from reflection_bridge import contact_reflection_diagonal
from snaperz import states, sweep
from wall_kernels import complete, exceptional_prefix
from wall_wait import check_trace, event, finish, write_trace


def search(exe, words, *args):
    rows = "".join(" ".join(map(str, x))+"\n" for x in words)
    result = subprocess.check_output([exe, *args], input=rows, text=True)
    return [json.loads(s) for s in result.splitlines()]


def literal(x, tail, inverse, cap=None):
    step = inverse_sweep if inverse else sweep
    y = x
    t = 0
    while cap is None or t < cap:
        y = step(y)
        t += 1
        if any(y[-tail:]):
            return "hit", t, list(y)
        if y == x:
            return "silent", t, list(x)
    return "cap", t, list(y)


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class EventClockTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        directory = tempfile.TemporaryDirectory()
        cls.addClassCleanup(directory.cleanup)
        src = Path(__file__).with_name("event_clock.cpp")
        cls.exe = Path(directory.name)/"events"
        cls.portable = Path(directory.name)/"portable"
        for exe, extra in [(cls.exe, []), (cls.portable, ["-DLAYER_CLOCK_PORTABLE"])]:
            subprocess.run(["g++", "-std=c++17", "-O3", *extra, src, "-o", exe], check=True)

    def compare(self, words, k, inverse, cap=None, portable=False):
        expected = [literal(x, k, inverse, cap) for x in words]
        args = ["--tail", str(k)]
        if inverse:
            args.append("--inverse")
        if cap is not None:
            args += ["--cap", str(cap)]
        for exe in [self.exe, self.portable] if portable else [self.exe]:
            for force in [False, True]:
                observed = search(exe, words, *args, *(["--parity"] if force else []))
                for x, row, answer in zip(words, observed, expected, strict=True):
                    method = "paired" if not force and front(x) is None else "parity"
                    self.assertEqual(row["method"], method)
                    self.assertEqual((row["status"], row["steps"], row["row"]),
                                     answer, (x, args, force))
                    if "scanned" in row:
                        self.assertIsNone(cap)
                        self.assertTrue(any(x[-k:]))
                        self.assertEqual(tuple(row["row"]), contact_reflection_diagonal(x))
                        self.assertIn(2*row["scanned"]-row["steps"], (int(inverse), 1+inverse))

    def test_all_tails(self):
        for k in range(1, 10):
            xs = [x for n in range(k, 10) for x in states(n)]
            for inverse in [False, True]:
                self.compare(xs, k, inverse)

    def test_caps_and_silence(self):
        xs = [x for n in range(1, 8) for x in states(n)]
        for t in (0, 1, 2, 3, 5, 11, 25):
            for inverse in [False, True]:
                self.compare(xs, 1, inverse, t)
        x = (1, 2, 1, 0)
        self.assertEqual(search(self.exe, [x])[0]["status"], "silent")

    def test_limb_boundaries(self):
        xs = []
        for n in [31, 32, 63, 64, 65, 84, 86, 88, 125, 126, 127, 128, 129,
                  168, 170, 172, 253, 255, 257, 342, 1024, 1025]:
            x = (n,)+(0,)*(n-1)
            for _ in range(3):
                xs.append(x)
                x = sweep(x)
            xs.append((1, 2, 1, 0)+(n-4,)+(0,)*(n-5))
        for inverse in [False, True]:
            self.compare(xs, 1, inverse, 121, True)
            self.compare(xs, 25, inverse, 125, True)

    def test_reflection_across_limb_boundaries(self):
        # The packed root is K-fixed. Its first tail visit is n-k steps away.
        widths = [31, 32, 63, 64, 65, 84, 86, 126, 128, 168, 170, 172, 257, 342, 1024, 1025]
        for k in (1, 25):
            right = [(k,)+(1,)*(n-k)+(0,)*(k-1) for n in widths]
            left = [contact_reflection_diagonal(x) for x in right]
            for exe in (self.exe, self.portable):
                for flags in ([], ["--parity"]):
                    args = ["--tail", str(k), *flags]
                    forward = search(exe, left, *args)
                    reverse = search(exe, right, *args, "--inverse")
                    for i, n in enumerate(widths):
                        r = n-k
                        for item, stop, end in [(forward[i], r, right[i]),
                                                (reverse[i], r+1, left[i])]:
                            self.assertEqual((item["status"], item["steps"], item["scanned"]),
                                             ("hit", 2*r, stop))
                            self.assertEqual(tuple(item["row"]), end)

    def test_width_fifty_gap_and_restart(self):
        x = (7, 1, 1, 1, 0, 0, 0, 0, 0, 2, 3, 1, 0, 0, 0, 0,
             5, 1, 0, 0, 0, 0, 5, 1, 0, 0, 0, 2, 0, 0,
             5, 1, 1, 1, 0, 0, 0, 0, 1, 1, 1, 3, 0, 0, 1, 1, 1, 1, 1, 1)
        for args in [[], ["--parity"]]:
            r, = search(self.exe, [x], *args, "--inverse", "--cap", "293552")
            self.assertEqual((r["status"], r["steps"]), ("hit", 293552))
            fast, = search(self.exe, [x], *args, "--inverse")
            self.assertEqual(fast.pop("scanned"), 146777)
            self.assertEqual(fast, r)
            c, = search(self.exe, [x], *args, "--inverse", "--cap", "293551")
            self.assertEqual((c["status"], c["steps"]), ("cap", 293551))
            self.assertEqual(inverse_sweep(c["row"]), tuple(r["row"]))
            reverse, = search(self.exe, [r["row"]], *args)
            self.assertEqual(reverse["steps"], r["steps"])
            self.assertEqual(reverse["scanned"], 146776)
            self.assertEqual(tuple(reverse["row"]), x)

    def test_long_reflected_return(self):
        _, y = exceptional_prefix(56, 392)
        for _ in range(13):
            y = inverse_sweep(y)
        self.assertEqual(y[-1], 1)
        for exe in (self.exe, self.portable):
            for args in [[], ["--parity"]]:
                r, = search(exe, [y], *args)
                self.assertEqual((r["steps"], r["scanned"]), (2843240, 1421620))
                self.assertEqual(tuple(r["row"]), contact_reflection_diagonal(y))
                full, = search(exe, [y], *args, "--cap", "2843240")
                self.assertEqual(full["row"], r["row"])
                self.assertEqual(full["steps"], r["steps"])

    def test_exceptional_rows(self):
        names = [(24, 395, 4252), (56, 392, 2843227), (120, 395, 221033037)]
        for h, a, wait in names:
            _, x = exceptional_prefix(h, a)
            r, = search(self.exe, [x], "--cap", str(wait))
            self.assertEqual((r["status"], r["steps"], r["row"][-1]),
                             ("hit", wait, 1))
            if h == 56:
                v, = search(self.portable, [x], "--parity", "--cap", str(wait))
                self.assertEqual(v["row"], r["row"])
                self.assertEqual(v["steps"], wait)

    def test_wall_completion(self):
        for h, a in [(1, 2), (7, 8), (17, 200), (18, 430), (20, 418),
                     (24, 395), (24, 405), (32, 1408), (36, 419)]:
            self.assertEqual(finish(self.exe, h, a, 300), complete(h, a))
        with self.assertRaises(ValueError):
            event(self.exe, (1,), 0)
        with self.assertRaises(ValueError):
            event(self.exe, (1,), 1 << 64)

    def test_checkpoint_chain(self):
        path = self.exe.parent/"wait.jsonl"
        expected = complete(24, 395)
        for block in (501, 1063, 4252, 6000):
            self.assertEqual(write_trace(path, self.exe, 24, 395, block), expected)
            self.assertEqual(check_trace(path, self.portable, jobs=3), expected)
        write_trace(path, self.exe, 24, 395, 1063)
        saved = list(map(json.loads, path.read_text().splitlines()))
        for cut in (1, 2, 4):
            path.write_text("".join(json.dumps(item)+"\n" for item in saved[:cut]))
            with self.assertRaises(ValueError):
                check_trace(path, self.exe)
        for i in (1, 2, -1):
            for change in (1, -1):
                saved[i][0] += change
                path.write_text("".join(json.dumps(item)+"\n" for item in saved))
                with self.assertRaises(ValueError):
                    check_trace(path, self.exe, jobs=2)
                saved[i][0] -= change
        saved[-1][1] = [1]*24
        path.write_text("".join(json.dumps(item)+"\n" for item in saved))
        with self.assertRaises(ValueError):
            check_trace(path, self.exe)

    def test_invalid(self):
        for args, row in [([], "2"), ([], "0 2"), ([], "3 0"), ([], "-1 3"),
                          ([], "1.0"), ([], "4294967296"), ([], ""),
                          (["--unknown"], "1"), (["--cap", "-1"], "1"),
                          (["--tail", "0"], "1"), (["--tail", "2"], "1")]:
            r = subprocess.run([self.exe, *args], input=row+"\n",
                               text=True, capture_output=True, check=False)
            self.assertEqual(r.returncode, 2)


if __name__ == "__main__":
    unittest.main()

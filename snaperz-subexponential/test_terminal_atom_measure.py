from collections import Counter
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from terminal_atoms import factor, size
from terminal_component import Vertex
from terminal_turns import enter


def literal(n):
    v = root = Vertex(False, enter((1,)*(n-2)))
    ticks = 0
    letters = []
    while True:
        a = factor(v)
        letters.append((a.atom, len(a.left)))
        y = v.turn.read()
        ticks += v.weight(y)[0]
        v = v.cross(y).mirror()
        if v == root:
            break
    c = Counter(atom for atom, _ in letters)
    uses = Counter(size(atom) for atom, _ in letters)
    names = Counter(map(size, c))
    pairs = set(zip(letters, letters[1:]+letters[:1]))
    return ([n, ticks, len(letters), uses[n], len(c), len(set(letters)),
             len(pairs), max(c.values())],
            [[i, uses[i], names[i]] for i in sorted(uses) if uses[i]])


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class AtomMeasureTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.binary = Path(tmp.name)/"measure"
        subprocess.run(["g++", "-std=c++17", "-O2",
                        Path(__file__).with_name("terminal_atom_measure.cpp"),
                        "-o", cls.binary], check=True)

    def test_literal(self):
        for n in range(2, 31):
            total, details = literal(n)
            output = subprocess.check_output(
                [self.binary, str(n), str(total[1]), "--detail"], text=True
            )
            data = [list(map(int, x.split()[::2])) for x in output.splitlines()]
            self.assertEqual(data, [total]+details)

    def test_large_and_cap(self):
        output = subprocess.check_output(
            [self.binary, "69", "1125011"], text=True
        )
        self.assertEqual(list(map(int, output.split()[::2])),
                         [69, 1125011, 168414, 2, 1187, 1447, 2938, 29200])
        capped = subprocess.run([self.binary, "35", "201660"], capture_output=True)
        self.assertNotEqual(capped.returncode, 0)
        self.assertIn(b"cap reached", capped.stderr)

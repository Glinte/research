"""Cross-check the C++ maxima with separate Python words and literal sets."""

from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from carry_return_roles import Role, Roles
from snaperz import reference_count
from test_local_history_measure import peak


def expected(n, depth):
    spec = Roles(n, depth)
    state = spec.initial
    frames, gaps = [], []
    for _ in range(reference_count(n)['period']):
        frame, state = spec.frame(state)
        frames.append(frame)
        gaps.append(spec.decode(state)[0])
    best = {}

    def record(label, i, data):
        d, k = peak(tuple(data))
        a, b, _ = best.get(label, (0, 1, 0))
        if a*k < d*b:
            best[label] = d, k, i

    for i, word in enumerate(zip(*gaps)):
        record('A', i, word)
        record('Z', i, (max(a-2, 0) for a in word))
    for role in spec.keys:
        if isinstance(role, Role) and any(role in f for f in frames):
            label = ' '.join(map(str, role[1:]))
            record(label, role.i, (int(role in f) for f in frames))
    return len(frames), best


@unittest.skipUnless(shutil.which('g++'), 'C++17 compiler required')
class RoleMeasureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.binary = Path(tmp.name)/'roles'
        subprocess.run(['g++', '-std=c++17', '-O2',
                        Path(__file__).with_name('carry_return_role_measure.cpp'),
                        '-o', cls.binary], check=True)

    def test_comparison(self):
        for depth in (0, 1, 2, 5):
            for n in range(2, 13):
                length, best = expected(n, depth)
                output = subprocess.check_output(
                    [self.binary, str(n), str(depth), str(length)], text=True)
                header, *lines = output.splitlines()
                self.assertEqual(header, f'{n} {depth} {length}')
                report = {}
                for line in lines:
                    label, d, k, i = line.rsplit(' ', 3)
                    report[label] = int(d), int(k), int(i)
                self.assertEqual(report, best)

    def test_cap(self):
        stop = subprocess.run([self.binary, '8', '2', '1'], capture_output=True)
        self.assertNotEqual(stop.returncode, 0)
        self.assertIn(b'period cap', stop.stderr)


if __name__ == '__main__':
    unittest.main()

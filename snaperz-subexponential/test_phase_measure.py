from itertools import accumulate, product
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from test_phase_layout import Table, retimed


def distinct(rows):
    return len({frozenset((tail, t-min(v.values())) for tail, t in v.items())
                for v in rows.values()})


@unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
class MeasureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.binary = Path(tmp.name)/"measure"
        subprocess.run(["g++", "-std=c++17", "-O2",
                        Path(__file__).with_name("phase_measure.cpp"), "-o", cls.binary],
                       check=True)

    def test_orders(self):
        for n in list(range(1, 9))+[11]:
            data = retimed(n, (0,)*(n-1))
            table = Table(n, data)
            left = max(distinct(table.rows(0, i)) for i in range(1, n+1))
            right = max(distinct(table.rows(i, n)) for i in range(n))
            tree = table.optimum(0, n)
            orders = tree
            for bits in product(range(2), repeat=max(n-2, 0)):
                h = tuple(accumulate(bits, initial=0))[:n-1]
                orders = min(orders, Table(n, retimed(n, h)).optimum(0, n))
                Table.rows.cache_clear()
                Table.optimum.cache_clear()
            output = subprocess.check_output([self.binary, str(n), str(len(data)), "--orders"],
                                             text=True)
            self.assertEqual(list(map(int, output.split()[::2])),
                             [n, len(data), left, right, tree, orders])

    def test_larger_width(self):
        output = subprocess.check_output([self.binary, "31", "115318"], text=True)
        self.assertEqual(output.split(), "31 period 115318 prefix 35705 suffix 31814 tree 8786".split())
        capped = subprocess.run([self.binary, "31", "115317"], text=True, capture_output=True)
        self.assertNotEqual(capped.returncode, 0)
        self.assertIn("cap reached", capped.stderr)


if __name__ == "__main__":
    unittest.main()

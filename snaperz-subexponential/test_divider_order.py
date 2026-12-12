import shutil
import subprocess
import tempfile
import unittest
from itertools import product
from pathlib import Path

from divider_order import lap, pulses, upper, witness
from frontier_divider import lap as direct
from frontier_divider import retreat

ROOT = Path(__file__).parent
WORDS = ROOT / "results/divider-order.txt"


class OrderTests(unittest.TestCase):
    def test_seed(self):
        for r in range(8):
            lower = {lap(z).slots for z in product(range(4), repeat=r)}
            self.assertEqual(lower, {upper(r)})

    def test_bits(self):
        for r in range(6):
            for z in product(range(4), repeat=r):
                self.assertEqual(lap(z), direct(z))
                y = z
                p, word = list(pulses(z))[-1]
                for t in range(p):
                    self.assertEqual((word >> t) & 1, not y or y[-1] == 3)
                    y = retreat(y)
                self.assertEqual(y, z)

    def test_search(self):
        for r, line in enumerate(WORDS.read_text().splitlines(), 8):
            z = tuple(map(int, line))
            self.assertEqual(len(z), r)
            if r <= 20:
                self.assertEqual(witness(r), z)
                result = lap(z)
                self.assertEqual(result.slots, upper(r))
                self.assertEqual(result.pulses, 1 << (r-2))

    @unittest.skipUnless(shutil.which("g++"), "C++ verifier needs g++")
    def test_all_witnesses(self):
        with tempfile.TemporaryDirectory() as tmp:
            check = Path(tmp) / "check"
            subprocess.run(["g++", "-std=c++17", "-O3", ROOT/"divider_order_check.cpp",
                            "-o", check], check=True)
            result = subprocess.run([check], check=True, input=WORDS.read_bytes(),
                                    capture_output=True)
            self.assertEqual(result.stdout.strip(), b"verified 8 through 32")


if __name__ == '__main__':
    unittest.main()

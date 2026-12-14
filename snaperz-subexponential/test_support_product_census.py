"""Literal graph checks for the support product scale."""

from itertools import product
from pathlib import Path
from random import Random
import shutil
import subprocess
import tempfile
import unittest

from test_support_repeat import lap, records


def components(c, scale):
    """Test every pair by slicing, then run a graph traversal."""
    n = len(c)
    neighbors = [set() for _ in c]
    for i in range(n):
        for j in range(i+1, n):
            r = scale*(j-i)
            if r > i or j+r >= n:
                break
            if c[i-r:i+r+1] == c[j-r:j+r+1]:
                neighbors[i].add(j)
                neighbors[j].add(i)
    unseen = set(range(n))
    while unseen:
        group = set()
        pending = {unseen.pop()}
        while pending:
            i = pending.pop()
            group.add(i)
            pending.update(neighbors[i] - group)
        unseen -= group
        yield group


def mixed(c, a, b, scale):
    return [g for g in components(c, scale)
            if len({a[i] for i in g}) > 1 and len({b[i] for i in g}) > 1]


@unittest.skipUnless(shutil.which('g++'), 'C++17 compiler required')
class ProductCensusTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.exe = Path(tmp.name)/'product-census'
        src = Path(__file__).with_name('support_product_census.cpp')
        subprocess.run(['g++', '-O3', '-std=c++17', src, '-o', cls.exe], check=True)

    def verify(self, c, a, b, answer):
        scale, x, y, d = answer
        self.assertGreaterEqual(scale, 1)
        self.assertFalse(mixed(c, a, b, scale), (c, a, b, answer))
        if scale == 1:
            self.assertEqual((x, y, d), (0, 0, 0))
            return
        self.assertGreater(d, 0)
        self.assertTrue(any(x-1 in g and y-1 in g for g in mixed(c, a, b, scale-1)),
                        (c, a, b, answer))
        self.assertNotEqual(a[x-1], a[y-1])
        self.assertNotEqual(b[x-1], b[y-1])

    def words(self, cases):
        source = ''.join(' '.join(t)+'\n' for t in cases)
        output = subprocess.check_output([self.exe, '--words'], text=True, input=source)
        answers = [tuple(map(int, row.split())) for row in output.splitlines()]
        self.assertEqual(len(answers), len(cases))
        for triple, answer in zip(cases, answers):
            self.verify(*triple, answer)
        return answers

    def test_graph(self):
        # The two changes on the interior path need different edges.
        result, = self.words([('aaaaa', '01100', '00110')])
        self.assertEqual(result, (2, 2, 4, 1))
        binary = [''.join(t) for t in product('01', repeat=5)]
        self.words(list(product(binary, repeat=3)))

    def test_periodic(self):
        rng = Random(501)
        cases = []
        for _ in range(500):
            n, d = rng.randrange(4, 70), rng.randrange(1, 10)
            block = rng.choices('01', k=d)
            c = [block[i%d] for i in range(n)]
            for _ in range(rng.randrange(3)):
                c[rng.randrange(n)] = '2'
            a = ''.join(rng.choices('01234', k=n))
            b = ''.join(rng.choices('01', k=n))
            cases.append((''.join(c), a, b))
        self.words(cases)

    def test_packed(self):
        widths = range(1, 21)
        args = list(map(str, widths))
        lines = subprocess.check_output([self.exe, '--sites', *args], text=True)
        measured = [tuple(map(int, row.split())) for row in lines.splitlines()]
        self.assertEqual(len(measured), sum(n-1 for n in widths))
        worst = {}
        for n in widths:
            rows = [x+(0,) for x in lap(n)]
            worst[n] = (n, len(rows), 0, 1, 0, 0, 0)
            for i in range(1, n):
                result = measured.pop(0)
                self.assertEqual(result[:3], (n, len(rows), i))
                c, a, b = zip(*(r[:3] for r in records(rows, i)))
                self.verify(c, a, b, result[3:])
                if result[3] > worst[n][3]:
                    worst[n] = result
        lines = subprocess.check_output([self.exe, *args], text=True)
        self.assertEqual([tuple(map(int, line.split())) for line in lines.splitlines()],
                         list(worst.values()))
        self.assertEqual(worst[15], (15, 225, 13, 2, 35, 36, 1))

    def test_nonpacked(self):
        cases = [('a'*(6*k), '242222'*k, '101101'*k) for k in range(1, 14)]
        for k, result in enumerate(self.words(cases), 1):
            self.assertEqual(result[0], 3*k-1)

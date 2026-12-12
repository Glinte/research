import unittest
from collections import Counter
from math import lcm

from controlled_peak import positions
from cut_time_anchor import Trace
from cut_time_turns import departure, head_count, last_trace
from snaperz import states, sweep


def lap(x):
    y = x
    while True:
        y = sweep(y)
        yield positions(y)
        if y == x:
            return


def period(word):
    for d in range(1, len(word)+1):
        if len(word) % d == 0 and word[:d] * (len(word)//d) == word:
            return d


class TurnTests(unittest.TestCase):
    def test_heads(self):
        for n in range(1, 10):
            sizes = Counter(x[0] for x in states(n))
            for a in range(1, n+1):
                self.assertEqual(head_count(n, a), sizes[a])
                self.assertLessEqual(sizes[a], sizes[1])

    def test_all_orbits(self):
        for n in range(3, 10):
            visited = set()
            for x in states(n):
                if positions(x) in visited:
                    continue
                rows = tuple(lap(x))
                visited.update(rows)
                columns = tuple(zip(*rows))
                periods = tuple(map(period, columns))
                for m in range(2, n):
                    d = periods[m-1]
                    if d == 1:
                        continue
                    word = columns[m-1]
                    for i, r in enumerate(word):
                        j = i+1
                        if word[j % len(word)] >= r:
                            continue
                        stays = 0
                        while word[j % len(word)] <= word[j-1]:
                            stays += word[j % len(word)] == word[j-1]
                            j = (j % len(word)) + 1
                        self.assertEqual(stays, rows[i][m:].count(r))
                    driver = Trace.pack(word[:d])
                    turn = departure(driver)
                    row = rows[(turn.phase-1) % d]
                    self.assertEqual(turn.shared, row[m:].count(turn.maximum))
                    self.assertLessEqual(lcm(d, *periods[m:]) // d,
                                         head_count(n-m+1, 1 + turn.shared))
                    if m == n-1 and periods[-1] > 1:
                        self.assertEqual(tuple(last_trace(driver)), columns[-1][:d])

    def test_strict_division(self):
        x = (18,) + (0,)*16 + (3, 0, 1, 0, 3, 0, 0, 1, 1, 0, 1)
        columns = tuple(zip(*lap(x)))
        self.assertEqual((period(columns[-2]), period(columns[-1])), (468, 234))
        copies = 10**400
        word = last_trace(Trace.pack(columns[-2]).repeat(copies))
        self.assertEqual(word.length, copies * 468)
        self.assertEqual(word.count(27), copies * 466)

    def test_sharp_multiplier(self):
        columns = tuple(zip(*lap((1, 1, 2, 0, 1, 1, 2, 0, 1, 1))))
        self.assertEqual(tuple(map(period, columns[-3:])), (35, 70, 70))

    def test_constant_rejected(self):
        with self.assertRaises(ValueError):
            last_trace(Trace.pack((1, 1, 1)))

"""Independent checks for discharge events and their moving frontiers."""

import unittest

from arithmetic_return_family import inverse_sweep
from carry_return_gaps import (
    DROP, PAIR, WALK, Drop, Groups, Run, Tail, Walks, lifetime, start, step,
)
from local_history_words import Words
from snaperz import states


def events(path):
    """Derive fields from the literal support diagram."""
    data = {}
    n = len(path[0])
    for t, row in enumerate(path[:-1]):
        occupied = [i for i, x in enumerate(row) if x]
        for j, i in enumerate(occupied):
            left = int(i > 0 and row[i-1] > 0)
            k = occupied[j+1] if j+1 < len(occupied) else n+1
            if k == i+1:
                data.setdefault((i, PAIR), []).append(left)
                continue
            before, gains = t, 0
            while before and i+1 < n and path[before-1][i] and path[before-1][i+1]:
                before -= 1
                gains += i == 0 or not path[before][i-1]
            e = Drop(row[i], left, k, gains, t-before)
            data.setdefault((i, DROP), []).append(e)
            rightmost = max(r for r in range(min(n, k)) if path[t+1][r])
            data.setdefault((k, WALK), []).append(rightmost-i)
    return data


def trace(n, laps=1):
    path = [(n,) + (0,)*(n-1)]
    while laps:
        path.append(inverse_sweep(path[-1]))
        laps -= path[-1] == path[0]
    return path, events(path)


class Gaps(unittest.TestCase):
    def test_frontiers(self):
        for n in range(1, 9):
            for x in states(n):
                y = inverse_sweep(x)
                _, records = step(tuple(map(Tail, x)))
                self.assertEqual(records, {key: seq[0] for key, seq in events([x, y]).items()})
                for k in range(2, n):
                    old = not x[k-1] and x[k]
                    new = not y[k-1] and y[k]
                    if old:
                        self.assertEqual(bool(new), not y[k-1])
                    if new and not old:
                        self.assertGreater(x[k-1], 1)
                        self.assertTrue(x[k-2])
                        self.assertTrue(y[k-2])

    def test_walks(self):
        for n in range(1, 17):
            path, data = trace(n)
            state = start(n)
            actual = {}
            for row in path[1:]:
                state, records = step(state)
                self.assertEqual(tuple(c.x for c in state), tuple(row))
                for key, c in records.items():
                    actual.setdefault(key, []).append(c)
            self.assertEqual(actual, data)
            w = Words()
            walks = Walks(w)
            for k in range(2, n):
                x = w.build(data.get((k, WALK), []))
                _, tag = walks.scan(x, k-2, False, k-2)
                lives = Groups(w).word(w.build(lifetime(w.at(tag, j)) for j in range(w.size[tag])))
                lengths = []
                run = 0
                for row in path:
                    if row[k] and not row[k-1]:
                        run += 1
                    elif run:
                        lengths.append(Run(0, run, 0, 1))
                        run = 0
                self.assertTrue(w.equal(lives, w.build(lengths)))

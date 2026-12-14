"""Checks of all-width extremal supplies using literal binary sweeps."""

from collections import defaultdict, deque
from heapq import heappop, heappush
from itertools import product
from unittest import TestCase

from binary_clamp import advance, constrained_return, erasure_bound
from snaperz import reference_count, states, sweep


def encode(row):
    return "".join("1" * x + "0" for x in row)


def section_distance(start, target, allow_shortcuts):
    queue = [(0, start)]
    seen = set()
    while queue:
        dist, y = heappop(queue)
        if y == target:
            return dist
        if y in seen:
            continue
        seen.add(y)
        row = sweep(y + (1,))
        weight = 1
        while not row[-1]:
            row = sweep(row)
            weight += 1
        heappush(queue, (dist + weight, row[:-1]))
        if allow_shortcuts:
            heappush(queue, (dist + 1, sweep(y)))
    raise AssertionError("target unreachable on the packed section")


class BinaryClamp(TestCase):
    def test_all_reachable_comparisons(self):
        for width in range(1, 11):
            words = map("".join, product("01", repeat=width))
            seen = {(word, word) for word in words}
            todo = deque(seen)
            while todo:
                upper, other = todo.popleft()
                self.assertTrue(other.startswith(upper.rstrip("1")))
                successor = advance(upper, "1")
                for supply in "01":
                    pair = successor, advance(other, supply)
                    if pair not in seen:
                        seen.add(pair)
                        todo.append(pair)

    def test_free_supply(self):
        for n in range(1, 21):
            period = reference_count(n)["period"]
            for width in range(n, 2 * n + 2):
                predicted = erasure_bound(n, width) if width <= 2 * n else period
                word = "1" * n + "0" * (width - n)
                for t in range(1, predicted + 1):
                    word = advance(word, "1")
                    self.assertEqual(word.startswith("1" * n), t == predicted)

    def test_constrained_returns(self):
        for n in range(1, 15):
            values = [constrained_return(n, width) for width in range(n, 2 * n)]
            self.assertEqual(values, sorted(values))
            self.assertEqual(values[-1], reference_count(n)["period"])
            for s, value in enumerate(values[:-1]):
                self.assertGreaterEqual(value, erasure_bound(n, n + s + 2))

    def test_projected_edges(self):
        for n in range(1, 10):
            ordinary = [(encode(x), encode(sweep(x))) for x in states(n)]
            for width in range(n, 2 * n):
                edges = defaultdict(set)
                for src, dst in ordinary:
                    edges[src[:width]].add(dst[:width])
                if width % 2 == 0:
                    for x in states(width // 2):
                        edges[encode(x)].add(encode(sweep(x)))
                for word, successors in edges.items():
                    inputs = "0" if word.count("1") == n else "01"
                    self.assertEqual(successors, {advance(word, b) for b in inputs})

    def test_penultimate_cut(self):
        target = ()
        for n in range(2, 12):
            inverse = {sweep(x): x for x in states(n - 1)}
            target = inverse[target + (1,)]
            start = (1,) * (n - 1)
            ramp = 2 * (n - 1)
            self.assertEqual(
                ramp + section_distance(start, target, True),
                constrained_return(n, 2 * n - 2),
            )
            self.assertEqual(
                ramp + section_distance(start, target, False),
                reference_count(n)["period"],
            )

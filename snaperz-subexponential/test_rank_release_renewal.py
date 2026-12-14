"""Exhaustive checks of the deadline decomposition for reverse erasure."""

from itertools import accumulate, product
from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from defect_front import front
from snaperz import states, sweep


def action(x, grow, batch):
    for _ in range(batch):
        if grow:
            x += (1,)
        elif not x or x[-1]:
            return None
        x = inverse_sweep(x)
    return x


def deadline(v, batch, limit):
    x = action(v, True, batch)
    for t in range(1, limit):
        x = action(x, False, batch)
        if x is None:
            return t
    return limit


def replay(x, gaps, batch):
    for gap in gaps:
        for i in range(gap):
            x = action(x, i == 0, batch)
            if x is None:
                raise AssertionError("an encoded wait was illegal")
    return x


def records(x, budget, batch, gaps=()):
    yield gaps, x
    for gap in range(1, budget+1):
        x = action(x, gap == 1, batch)
        if x is None:
            break
        yield from records(x, budget-gap, batch, gaps+(gap,))


def encode(v, gaps, batch):
    blocks = []
    while gaps:
        stop = deadline(v, batch, sum(gaps))
        k = used = 0
        while k < len(gaps) and used+gaps[k] <= stop:
            used += gaps[k]
            k += 1
        block = gaps[1:k]
        if k < len(gaps):
            block += (stop-used+1,)
        replay((), block, batch)
        blocks.append(block)
        v = replay(v, gaps[:k], batch)
        gaps = gaps[k:]
    return tuple(blocks)


def decode(v, duration, blocks, batch):
    gaps = ()
    for i, block in enumerate(blocks):
        if i+1 == len(blocks):
            next_gaps = (duration-sum(block),)+block
        else:
            first = deadline(v, batch, duration)-sum(block)+1
            next_gaps = (first,)+block[:-1]
        v = replay(v, next_gaps, batch)
        duration -= sum(next_gaps)
        gaps += next_gaps
    return gaps


def erases_within(x, steps):
    for _ in range(steps):
        if not x:
            break
        x = sweep(x)
        if x[-1]:
            x = x[:-1]
    return not x


class RenewalTest(TestCase):
    def test_records(self):
        for batch, ticks in ((1, 9), (2, 6)):
            for width in range(4):
                for v in product(range(4), repeat=width):
                    seen = set()
                    for gaps, x in records(v, ticks, batch):
                        code = encode(v, gaps, batch)
                        h = sum(gaps)
                        self.assertEqual(len(gaps), sum(map(len, code))+bool(code))
                        self.assertTrue(all(sum(b) <= h for b in code))
                        self.assertEqual(gaps, decode(v, h, code, batch))
                        for _ in range(batch*h):
                            x = sweep(x)
                        self.assertEqual(x[:width], v)
                        z = x[width:]
                        self.assertEqual(len(z), sum(z))
                        self.assertTrue(all(a >= 0 for a in accumulate(b-1 for b in z)))
                        if batch == 2 and z:
                            self.assertIsNone(front(z))
                            self.assertEqual(z[0] % 2, 0)
                        self.assertNotIn((h, z), seen)
                        seen.add((h, z))

    def test_fresh(self):
        for batch in (1, 2):
            horizon = 12//batch
            words = {x for _, x in records((), horizon, batch) if len(x) <= 8}
            target = {()}
            for n in range(batch, 9, batch):
                for x in states(n):
                    if batch == 2 and (x[0] % 2 or front(x) is not None):
                        continue
                    if erases_within(x, batch*horizon):
                        target.add(x)
            self.assertEqual(words, target)

    def test_missing_row(self):
        x = (1, 2, 1, 0)
        y = sweep(x)
        while y != x:
            self.assertEqual(y[-1], 0)
            y = sweep(y)

    def test_activation(self):
        for n in range(1, 9):
            for x in states(n):
                inactive = set(range(n))
                missed = set(range(n))
                y = x
                while True:
                    heights = list(accumulate((a-1 for a in y), initial=0))
                    inactive = {i for i in inactive if not y[i]}
                    missed = {i for i in missed if heights[i]}
                    self.assertEqual(bool(inactive), bool(missed))
                    y = inverse_sweep(y)
                    if not inactive or y == x:
                        break

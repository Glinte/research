"""Finite checks for rank-source-steering.md."""

from unittest import TestCase

from snaperz import sweep, states


SILENT = (2, 0, 1, 2, 2, 0, 0)
SECTION = (2, 0, 1)


def delayed(x):
    """Use the extra choice at the first gate, then ordinary gates."""
    assert x[0] == 2 and x[1] in (0, 1)
    return (2+x[1],) + sweep((0,) + x[2:])


def ranks(x):
    return tuple(i for i, count in enumerate(x) for _ in range(count))


def delayed_ranks(y):
    """Hold the second particle, updating the rest from left to right."""
    assert y[:2] == (0, 0) and (len(y) == 2 or y[2] > 0)
    out = list(y[:2])
    for i in range(2, len(y)):
        a, b = out[-1], y[i]
        split = i+1 == len(y) or y[i+1] > b
        out.append(b - (b == a+1) + (b == a and split))
    return tuple(out)


def first_return(v):
    x = sweep((1,) + v)
    while x[0] != 1:
        x = sweep(x)
    return x[1:]


def transition(v, exponent):
    x = SECTION + v
    for _ in range(exponent):
        x = delayed(x) if x[:3] == (2, 1, 0) else sweep(x)
    if exponent:
        x = sweep(sweep(x))
    else:
        x = delayed(x)
    while x[:3] != SECTION:
        x = delayed(x)
    return x[3:]


class SteeringTests(TestCase):
    def test_only_second_particle_waits(self):
        for n in range(2, 10):
            for x in states(n):
                if x[0] == 2 and x[1] <= 1:
                    self.assertEqual(ranks(delayed(x)), delayed_ranks(ranks(x)))

    def test_transitions_and_reachability(self):
        for w in range(1, 10):
            images = {}
            for v in states(w):
                edges = []
                z = v
                for d in range(6):
                    if d in (0, 3, 5):
                        u = transition(v, d)
                        self.assertEqual(u, first_return(z))
                        edges.append(u)
                    z = sweep(z)
                images[v] = edges
            for column in zip(*images.values()):
                self.assertEqual(set(column), images.keys())
            todo = [(1,)*w]
            seen = set(todo)
            while todo:
                for u in images[todo.pop()]:
                    if u not in seen:
                        todo.append(u)
                        seen.add(u)
            self.assertEqual(seen, images.keys())

    def test_silence_and_splice(self):
        for m in range(1, 8):
            w = m+4
            ones = (1,)*(w+3)
            self.assertEqual(delayed(sweep(ones)), SECTION + first_return((1,)*w))
            self.assertEqual(delayed(SECTION + (1,)*w), sweep(ones))
            for v in states(m):
                x = SILENT + v
                for _ in range(17):
                    self.assertEqual(x[6], 0)
                    x = sweep(x)
                    v = sweep(v)
                    self.assertEqual(x[7:], v)
                self.assertEqual(x, SILENT + v)

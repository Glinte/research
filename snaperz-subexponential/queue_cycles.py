"""Periodic points of driven erasure queues truncated at any bit horizon.

A vertex stores the queue contents after the current row on a whole
cycle. Only the optional full word constructor keeps bit histories.
"""

from dataclasses import dataclass

from snaperz import sweep


def step(x, a):
    """Output bit and next queue on one incoming bit."""
    y = sweep((1,)*a+x)
    if y and y[-1]:
        return 1, y[:-1]
    return 0, y


def drive(x, bits):
    out = []
    for a in bits:
        b, x = step(x, a)
        out.append(b)
    return tuple(out)


@dataclass(frozen=True)
class Lift:
    bits: tuple
    queues: tuple

    def tile(self):
        return tuple(v for x in self.queues for v in x)


def _lap(queues, a):
    incoming = []
    following = []
    for x in queues:
        incoming.append(a)
        a, y = step(x, a)
        following.append(y)
    return a, Lift(tuple(incoming), tuple(following))


def lifts(queues):
    """The children of one oriented cycle. Use the same first column."""
    b, left = _lap(queues, 0)
    c, right = _lap(queues, 1)
    if b and not c:
        return (Lift(left.bits+right.bits, left.queues+right.queues),)
    return tuple(q for i, (j, q) in enumerate(((b, left), (c, right))) if i == j)


def _check(x, steps):
    if type(steps) is not int or steps < 0:
        raise ValueError("nonnegative horizon required")
    if not x:
        raise ValueError("the identity queue has no nonempty tile")
    h = 0
    for v in x:
        if type(v) is not int or v < 0:
            raise ValueError("nonnegative integer cells required")
        h += v-1
        if h < 0:
            raise ValueError("negative prefix height")
    if h:
        raise ValueError("unbalanced input")


def cycles(x, steps):
    """All cycles of the input-output map on words of the supplied length."""
    _check(x, steps)
    frontier = [(((),), (tuple(x),))]
    for _ in range(steps):
        new = []
        for words, queues in frontier:
            for child in lifts(queues):
                w = tuple(words[i % len(words)]+(a,) for i, a in enumerate(child.bits))
                new.append((w, child.queues))
        frontier = new
    return tuple(frontier)


def events(x, steps):
    """Only splits and doublings. Row is the length of the parent input."""
    _check(x, steps)
    pending = [(0, (tuple(x),))]
    while pending:
        t, q = pending.pop()
        while t < steps:
            children = lifts(q)
            if len(children) > 1:
                yield t, 'split', q
                pending.append((t+1, children[1].queues))
            elif len(children[0].queues) > len(q):
                yield t, 'double', q
            q = children[0].queues
            t += 1

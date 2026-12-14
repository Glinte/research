"""Counting reverse erasure schedules from arbitrary starting rows."""

from fractions import Fraction
from functools import cache

from arithmetic_return_family import inverse_sweep
from erasure_polynomials import insert, records
from queue_cycles import drive
from reverse_erasure import dual


def children(x):
    """The possible states after one growth followed by any legal waits."""
    y = inverse_sweep(x+(1,))
    while True:
        yield y
        if y[-1]:
            return
        y = inverse_sweep(y)


def descendants(x, m):
    """Count schedules of m growths, requiring growth in the first step."""
    if type(m) is not int or m < 0:
        raise ValueError("nonnegative growth count required")
    if not m:
        return 1
    return sum(descendants(y, m-1) for y in children(x))


def prefix_count(word, m):
    """Count the schedules requiring at most len(word) waits in total.

    The word is the ordinary G deletion trace of the reflected initial row.
    """
    if type(m) is not int or m < 0:
        raise ValueError("nonnegative growth count required")

    @cache
    def visit(w, remaining):
        if not remaining:
            return 1
        out = insert(w)
        k = out.index(1) if 1 in out else len(out)
        return sum(visit(out[j:], remaining-1) for j in range(k+1))

    return visit(word, m)


def record(x, h):
    return drive(dual(x), (0,)*h)


class Uniform:
    """A finite lower bound using an adversarial new bit after every wait."""

    def __init__(self, h):
        if type(h) is not int or h < 1:
            raise ValueError("positive observation length required")
        self.words = sorted(records(h), reverse=True)
        index = {w: j for j, w in enumerate(self.words)}
        self.grow = [index[insert(w)] for w in self.words]
        self.wait = []
        for j, w in enumerate(self.words):
            if w[0]:
                continue
            # At the all-zero word take the first non-loop transition.
            choices = [index[v] for b in (0, 1)
                       if (v := w[1:]+(b,)) != w and v in index]
            assert choices and max(choices) < j
            self.wait.append((j, choices))

    def accumulate(self, values):
        """A lower bound on the sum along the initial zero string."""
        work = list(values)
        for j, choices in self.wait:
            work[j] += min(work[k] for k in choices)
        return work

    def apply(self, values):
        partial = self.accumulate(values)
        return [partial[j] for j in self.grow]

    def iterate(self, steps):
        if type(steps) is not int or steps < 0:
            raise ValueError("nonnegative iteration count required")
        values = [1]*len(self.words)
        for _ in range(steps):
            values = self.apply(values)
        return values

    def bound(self, steps):
        """One exact lower bound on the exponential rate."""
        f = self.iterate(steps)
        return min(Fraction(a, b) for a, b in zip(self.apply(f), f))


if __name__ == "__main__":
    from sys import argv

    model = Uniform(int(argv[1]))
    bound = model.bound(int(argv[2]))
    print(len(model.words), bound, float(bound))

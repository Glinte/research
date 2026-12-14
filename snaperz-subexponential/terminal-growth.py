"""Count packed returns at any fixed pair of particle ranks. See terminal-growth.md."""

from collections import Counter
from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from reflection_bridge import contact_reflection_diagonal
from snaperz import sweep


def split(x, k):
    """Use one-based ranks k,k+1. Return None on a tie, else the padded cut."""
    total = 0
    for i, a in enumerate(x):
        total += a
        if total > k:
            return None
        if total == k:
            if x[i+1] == 0:
                raise ValueError("the ranks are already separated by more than one")
            return Cut(x[:i+1]+(0,)*(k-i-1), x[i+1:])
    raise ValueError("invalid rank")


@dataclass(frozen=True)
class Cut:
    left: tuple
    right: tuple

    @property
    def q(self):
        return 1+max(i for i, a in enumerate(self.left) if a)

    @property
    def threshold(self):
        return len(self.left)-self.q+1

    def row(self):
        return self.left[:self.q]+self.right

    def reflected(self, end, shifted):
        return contact_reflection_diagonal(end) == self.left and retiming_word(self.right) == shifted

    def resume(self, length, end, shifted):
        if length == 1:
            return sweep(self.row())
        return end[:self.q-1]+sweep((1,)+shifted)


class CounterAtRank:
    def __init__(self):
        self.work = Counter()

    def first(self, cut):
        """First positive visit by rank k to any of the last threshold sites."""
        x = cut.left
        begin = len(x)-cut.threshold
        length = 0
        while True:
            x = sweep(x)
            length += 1
            if any(x[begin:]):
                self.work['left_steps'] += length
                self.work['longest'] = max(length, self.work['longest'])
                return length, x

    def power(self, v, steps):
        """Evaluate the suffix power. Count sweeps actually taken."""
        x = v
        for t in range(1, steps+1):
            x = sweep(x)
            self.work['right_steps'] += 1
            if x == v:
                for _ in range(steps % t):
                    x = sweep(x)
                    self.work['right_steps'] += 1
                break
        return x

    def packed(self, n, k):
        if not 1 <= k < n:
            raise ValueError("use 1 <= k < n")
        x = (1,)*n
        t = 0

        def finish(offset):
            p = n-1+2*t+offset
            eps = 0
            if p % 2 == 0:
                d = (offset-n+1)//2
                if d > 0:
                    eps = self.power(cut.right, d)[-1]
                else:
                    y = x
                    for _ in range(-d):
                        y = inverse_sweep(y)
                    eps = y[-1]
            return dict(period=p, epsilon=eps, pulses=(1+eps)*p-n+1)

        while True:
            cut = split(x, k)
            if t:
                self.work['bridges'] += 1
                y = x
                for _ in range(k-1):
                    y = sweep(y)
                target = retiming_word(x)
                if y == target:
                    return finish(k-1)
                if cut is None and sweep(y) == target:
                    return finish(k)
            if cut is None:
                x = sweep(x)
                t += 1
                continue
            self.work['contacts'] += 1
            length, end = self.first(cut)
            shifted = self.power(cut.right, length-1)
            if cut.reflected(end, shifted):
                return finish(k+length-1)
            x = cut.resume(length, end, shifted)
            t += length

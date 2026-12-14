"""Independent time strides for compressed histories. See carry-return-strides.md."""

from math import gcd, lcm
from typing import NamedTuple

from carry_return_linear import first_nonzero
from level_history import Check
from local_history_words import Progression, combine


def count(length, start, step):
    """Number of indices start, start+step, ... strictly below length."""
    return max(0, (length-start+step-1)//step)


class Stripe(NamedTuple):
    """Word X with lane a storing X[a::m], m the number of lanes."""
    lanes: tuple
    length: int

    @property
    def stride(self):
        return len(self.lanes)

    def at(self, w, index):
        q, a = divmod(index, self.stride)
        return w.at(self.lanes[a], q)

    def matches(self, w):
        """Starts 1..h of the prefix of length h in this word of length 2h."""
        h, m = self.length//2, self.stride
        assert self.length == 2*h and h > 0
        groups = []
        for a in range(min(h+1, m)):
            # Split the shift s=a+m*q. All tests below are on q.
            low, high = int(a == 0), (h-a)//m
            if low > high:
                continue
            part = Progression(low, high)
            for i in range(min(h, m)):
                length = count(h, i, m)
                pattern = w.slice(self.lanes[i], 0, length)
                extra, j = divmod(i+a, m)
                hit = w.near(pattern, self.lanes[j], low+extra, high+extra)
                part = part.intersect(hit.shift(-extra) if hit else None)
                if part is None:
                    break
            if part:
                groups.append(Progression(a + m*part.first, a + m*part.last, m*part.step))
        return combine(groups)


class Sample(Check):
    """Subsampled grammars shared by rebasing and local sum tests."""

    def __init__(self, words):
        super().__init__(words)
        self.parts = {}

    def sample(self, x, start, step):
        """Take x[start::step] where 0<=start<step."""
        w = self.w
        if start >= w.size[x]:
            return 0
        if step == 1 or w.size[x] == 1:
            return x
        key = x, start, step
        if key not in self.parts:
            a, b = w.children[x]
            right = (start-w.size[a]) % step
            self.parts[key] = w.join(self.sample(a, start, step), self.sample(b, right, step))
        return self.parts[key]

    def extract(self, stripe, start, step, size):
        """An arithmetic subsequence wholly in one lane of stripe."""
        m = stripe.stride
        assert step % m == 0
        index, a = divmod(start, m)
        skip = step//m
        q, r = divmod(index, skip)
        x = self.sample(stripe.lanes[a], r, skip)
        return self.w.slice(x, q, q+size)

    def common(self, x, stripe, start, step):
        """Compare a grammar x to an arbitrary-stride sample of stripe."""
        w = self.w
        length = w.size[x]
        cycle = stripe.stride//gcd(step, stripe.stride)
        good = length
        for i in range(min(cycle, length)):
            size = count(length, i, cycle)
            a = self.sample(x, i, cycle)
            b = self.extract(stripe, start+step*i, step*cycle, size)
            good = min(good, i + cycle*w.common(a, 0, b, 0, size))
        return good

    def sum(self, offers, law, ticks, modulus=None):
        """Check ticks 1..ticks-1. Each term is (key, offset in {-1,0}, map)."""
        stride = lcm(*(offers[key].stride for key, _, _ in law))
        good = ticks
        for i in range(1, min(stride+1, ticks)):
            if i >= good:
                break
            size = count(ticks, i, stride)
            terms = []
            for key, offset, f in law:
                x = self.extract(offers[key], i+offset, stride, size)
                terms.append(self.image(x, f) if f else x)
            bad = first_nonzero(self.w, terms, modulus=modulus)
            good = min(good, i + stride*bad)
        return good

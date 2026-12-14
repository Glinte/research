"""Exact substring searches in a persistent concatenation grammar.

The crossing table follows Lifshits, arXiv:cs/0604058, Section III.
All indices are zero-based. Search windows use inclusive endpoints.
"""

from math import gcd
from typing import NamedTuple


class Progression(NamedTuple):
    first: int
    last: int
    step: int = 1

    def count_terms(self):
        return (self.last - self.first) // self.step + 1

    def median(self):
        return self.first + (self.count_terms() // 2) * self.step

    def shift(self, amount):
        return Progression(self.first + amount, self.last + amount, self.step)

    def clip(self, low, high):
        a = max(low, self.first)
        b = min(high, self.last)
        a += (self.first - a) % self.step
        b -= (b - self.first) % self.step
        if a <= b:
            return Progression(a, b, self.step)

    def intersect(self, other):
        if other is None:
            return None
        d = gcd(self.step, other.step)
        delta = other.first - self.first
        if delta % d:
            return None
        m = other.step // d
        i = (delta // d * pow(self.step // d, -1, m)) % m
        start = self.first + i * self.step
        step = self.step * m
        end = min(self.last, other.last)
        start += max(0, (other.first - start + step - 1) // step) * step
        if start <= end:
            return Progression(start, end - (end - start) % step, step)


def combine(groups):
    """Disjoint subsets of positions known to form one progression."""
    data = [v for v in groups if v is not None]
    if not data:
        return None
    lo = min(v.first for v in data)
    hi = max(v.last for v in data)
    count = sum(v.count_terms() for v in data)
    if count == 1:
        return Progression(lo, hi)
    step, rem = divmod(hi-lo, count-1)
    assert not rem and step > 0
    return Progression(lo, hi, step)


class Words:
    """Interned immutable AVL ropes addressed by integers. Zero is empty."""

    def __init__(self):
        self.size = [0]
        self.height = [0]
        self.children = [None]
        self.value = [None]
        self.leaves = {}
        self.pairs = {}
        self.crossings = {}

    def letter(self, value):
        if value not in self.leaves:
            self.leaves[value] = len(self.size)
            self.size.append(1)
            self.height.append(1)
            self.children.append(None)
            self.value.append(value)
        return self.leaves[value]

    def _node(self, left, right):
        assert left and right and abs(self.height[left] - self.height[right]) <= 1
        key = (left, right)
        if key not in self.pairs:
            self.pairs[key] = len(self.size)
            self.size.append(self.size[left] + self.size[right])
            self.height.append(1 + max(self.height[left], self.height[right]))
            self.children.append(key)
            self.value.append(None)
        return self.pairs[key]

    def _balance(self, x, y):
        h = self.height
        if h[x] > h[y] + 1:
            a, b = self.children[x]
            if h[a] >= h[b]:
                return self._node(a, self._node(b, y))
            c, d = self.children[b]
            return self._node(self._node(a, c), self._node(d, y))
        if h[y] > h[x] + 1:
            a, b = self.children[y]
            if h[b] >= h[a]:
                return self._node(self._node(x, a), b)
            c, d = self.children[a]
            return self._node(self._node(x, c), self._node(d, b))
        return self._node(x, y)

    def join(self, x, y):
        if not x or not y:
            return x or y
        if self.height[x] > self.height[y] + 1:
            a, b = self.children[x]
            return self._balance(a, self.join(b, y))
        if self.height[y] > self.height[x] + 1:
            a, b = self.children[y]
            return self._balance(self.join(x, a), b)
        return self._node(x, y)

    def build(self, letters):
        x = 0
        for value in letters:
            x = self.join(x, self.letter(value))
        return x

    def at(self, x, i):
        if not 0 <= i < self.size[x]:
            raise IndexError(i)
        while self.children[x]:
            a, b = self.children[x]
            if i < self.size[a]:
                x = a
            else:
                i -= self.size[a]
                x = b
        return self.value[x]

    def slice(self, x, start, stop):
        """Half-open substring, retaining all complete subtrees."""
        assert 0 <= start <= stop <= self.size[x]
        if start == stop:
            return 0
        if not start and stop == self.size[x]:
            return x
        a, b = self.children[x]
        k = self.size[a]
        if stop <= k:
            return self.slice(a, start, stop)
        if start >= k:
            return self.slice(b, start-k, stop-k)
        return self.join(self.slice(a, start, k), self.slice(b, 0, stop-k))

    def near(self, pattern, text, lo, hi):
        """All starts in a window of width at most the pattern length."""
        length = self.size[pattern]
        if not length or hi - lo > length:
            raise ValueError("use a nonempty pattern and a short search window")
        # A match lies in one child or strictly crosses their seam.
        groups = []
        stack = [(text, 0)]
        while stack:
            word, start = stack.pop()
            if (start > hi or self.size[word] < length or
                    start + self.size[word] - length < lo):
                continue
            if word == pattern:
                groups.append(Progression(start, start))
                continue
            if not self.children[word]:
                # NestedWords can give one terminal a compressed internal
                # representation. Ordinary one-letter leaves are done.
                if self.size[word] > 1:
                    hits = self.terminal_near(pattern, word, lo-start, hi-start)
                    if hits is not None:
                        groups.append(hits.shift(start))
                continue
            a, b = self.children[word]
            mid = start + self.size[a]
            if lo < mid and hi + length > mid and length > 1:
                inside = self._cross(pattern, word)
                if inside is not None:
                    groups.append(inside.shift(start).clip(lo, hi))
            if lo + length <= mid:
                stack.append((a, start))
            if hi >= mid:
                stack.append((b, mid))
        return combine(groups)

    def _cross(self, pattern, text):
        key = (pattern, text)
        if key not in self.crossings:
            k = self.size[self.children[text][0]]
            size = self.size[pattern]
            lo = max(0, k-size+1)
            hi = min(k-1, self.size[text]-size)
            self.crossings[key] = combine(self._pieces(pattern, text, lo, hi))
        return self.crossings[key]

    def _pieces(self, pattern, text, lo, hi):
        """Match the longer child first, then test the other in periodic runs."""
        left, right = self.children[pattern]
        a, b = self.size[left], self.size[right]
        while lo <= hi:
            stop = min(hi, lo + max(a, b))
            if a >= b:
                starts = self.near(left, text, lo, stop)
                if starts is not None:
                    # In the overlapping left copies the next b letters
                    # agree, except within b of the final copy's end.
                    edge = starts.last - b
                    bulk = starts.clip(lo, edge)
                    if bulk is not None:
                        pos = bulk.first + a
                        if self.near(right, text, pos, pos) is not None:
                            yield bulk
                    tails = self.near(right, text, edge+1+a, starts.last+a)
                    if tails is not None:
                        yield starts.intersect(tails.shift(-a))
            else:
                matches = self.near(right, text, lo+a, stop+a)
                if matches is not None:
                    starts = matches.shift(-a)
                    edge = starts.first + a
                    bulk = starts.clip(edge, stop)
                    if bulk is not None:
                        if self.near(left, text, bulk.last, bulk.last) is not None:
                            yield bulk
                    heads = self.near(left, text, starts.first, edge-1)
                    yield starts.intersect(heads)
            lo = stop + 1

    def equal(self, a, b):
        if a == b:
            return True
        if self.size[a] != self.size[b]:
            return False
        return self.near(a, b, 0, 0) is not None

    def common(self, x, i, y, j, length):
        """Length of common extension from two indices, capped by length."""
        if length == 0 or (x == y and i == j):
            return length
        if self.at(x, i) != self.at(y, j):
            return 0
        if self.equal(self.slice(x, i, i+length), self.slice(y, j, j+length)):
            return length
        lo, hi = 1, length
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if self.equal(self.slice(x, i, i+mid), self.slice(y, j, j+mid)):
                lo = mid
            else:
                hi = mid
        return lo

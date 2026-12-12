"""Grow all even native stopped trees from two orders of the same Dyck steps."""

from dataclasses import dataclass


@dataclass(frozen=True)
class NativeLeaves:
    """Trailing U counts and ordinary successors in lexicographic leaf order."""

    runs: tuple
    successor: tuple

    def growth(self):
        h, f, m, d = paired_orders(self.runs, self.successor)
        return Combs(self.runs, h, f, m, tuple(t//2 for t in d))


def paired_orders(runs, successor, stays=None):
    """Match the two Dyck orders with optional waits immediately after D."""
    size = len(runs)
    # Lexical D_i is labelled ~i. Its paired U is labelled i-1 modulo size.
    # Negative indices in following store D slots, nonnegative ones U slots.
    heights = []
    stack = []
    following = [None]*(2*size)
    for i, length in enumerate(runs):
        stack.append((i-1) % size)
        heights.append(len(stack))
        letter = ~i
        for _ in range(length):
            nxt = stack.pop()
            following[letter] = nxt
            letter = nxt
        following[letter] = ~successor[i]

    # In time order, match each U to the D completing its excursion.
    seen = set()
    match = [None]*size
    duration = [None]*size
    for start in range(size):
        if start in seen:
            continue
        peak = i = start
        while i not in seen:
            seen.add(i)
            if heights[i] > heights[peak]:
                peak = i
            i = successor[i]
        letter = ~peak
        t = 0
        while True:
            letter = following[letter]
            t += 1
            if letter >= 0:
                stack.append((letter, t))
            else:
                u, first = stack.pop()
                match[u] = ~letter
                duration[~letter] = t-first+1
                if stays is not None:
                    t += stays[~letter]
            if letter == ~peak:
                break
    return tuple(heights), tuple(following), tuple(match), tuple(duration)


@dataclass(frozen=True)
class Combs:
    """The lower permutation with its matching in each of the two orders."""

    runs: tuple
    heights: tuple
    following: tuple
    match: tuple
    half: tuple

    def grow(self):
        """Expand all combs to obtain the next even mass."""
        runs = []
        base = []
        for s, length in zip(self.runs, self.half):
            base.append(len(runs))
            runs.extend([0, 0]+[1]*(length-1)+[s+2])

        def destination(letter):
            if letter < 0:
                return base[~letter]
            return base[self.match[letter]]+1

        successor = list(range(1, len(runs)+1))
        for i, first in enumerate(base):
            successor[first] = destination(self.following[~i])
            successor[first+self.half[i]+1] = destination(self.following[i])
        return NativeLeaves(tuple(runs), tuple(successor))

    def advance(self, i):
        """Induce the upper leaf permutation on the last leaf of each comb."""
        letter = self.following[i]
        while letter < 0:
            letter = self.following[letter]
        return self.match[letter]

    def packed(self):
        """Packed period and terminal visits two particles higher."""
        last = len(self.runs)-1
        i = last
        period = visits = 0
        while True:
            period += 2*(self.half[i]+1+self.runs[i])
            if self.heights[i] == self.heights[last]:
                visits += self.half[i]
            i = self.advance(i)
            if i == last:
                return period, visits


def tree(r):
    """Native stopped leaves at even mass r, including trailing-hole orbits."""
    if type(r) is not int or r < 2 or r % 2:
        raise ValueError("positive even mass required")
    result = NativeLeaves((1,), (0,))
    for _ in range(2, r, 2):
        result = result.growth().grow()
    return result


def count(n):
    if type(n) is not int or n < 2 or n % 2:
        raise ValueError("positive even width required")
    return (2, 1) if n == 2 else tree(n-2).growth().packed()

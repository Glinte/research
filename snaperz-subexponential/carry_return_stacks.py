"""Read separate state visits using switches between two child alphabets.

Label v belongs to node (level, v >> level), with leaves at level zero.
Stream (v, 0) holds visits, stream (v, k) holds destinations after v in
the subsequence restricted to its level-k node. The latter is written at
the destination event, so every stream is available online.
"""

from typing import NamedTuple


class Visit(NamedTuple):
    value: object
    previous: tuple
    delayed: tuple
    crossings: tuple


EMPTY = (-1, -1)
CLEAR = (EMPTY, EMPTY)


def depth(size):
    if size < 1:
        raise ValueError("the state alphabet must be nonempty")
    return (size - 1).bit_length()


def side(v, level):
    return (v >> (level - 1)) & 1


def mark(pair, a, b, level):
    """Update the most recent ordered pair crossing in each direction."""
    if a < 0 or b < 0 or side(a, level) == side(b, level):
        return pair
    if side(a, level):
        return pair[0], (a, b)
    return (a, b), pair[1]


class Recorder:
    """Online annotations, including the first label at each internal node."""

    def __init__(self, size):
        self.size = size
        self.height = depth(size)
        self.first = {}
        self.last = {}
        self.pairs = {}
        self.exits = {}

    def put(self, v, value=None):
        if not 0 <= v < self.size:
            raise ValueError("label outside alphabet")
        emitted = {}
        previous, delayed, crossings = [], [], []
        for k in range(1, self.height + 1):
            node = k, v >> k
            self.first.setdefault(node, v)
            u = self.last.get(node, -1)
            if u >= 0:
                emitted[u, k] = self.exits[u, k] = v
            self.last[node] = v
            previous.append(u)
            delayed.append(self.exits.get((v, k), -1))
            old = self.pairs.get(node, CLEAR)
            crossings.append(old)
            self.pairs[node] = mark(old, u, v, k)
        emitted[v, 0] = Visit(value, tuple(previous), tuple(delayed), tuple(crossings))
        return emitted


class Selection(NamedTuple):
    lengths: dict
    last: dict


class Routes:
    """Prefix selection, with any exhausted switch stream continued by stays.

    Even for malformed proposals this defines monotone prefix lengths.
    The actual verification must reject shortages in the selected prefixes.
    """

    def __init__(self, words, size, first, streams):
        self.w = words
        self.height = depth(size)
        self.first = first
        self.streams = streams
        self.totals = {}
        self.cache = {}

    def switches(self, word, k, bit):
        if not word:
            return 0
        key = word, k, bit
        if key not in self.totals:
            if self.w.children[word]:
                count = sum(self.switches(u, k, bit) for u in self.w.children[word])
            else:
                count = int(side(self.w.value[word], k) != bit)
            self.totals[key] = count
        return self.totals[key]

    def prefix_switches(self, word, k, bit, length):
        if not length:
            return 0
        if length >= self.w.size[word]:
            return self.switches(word, k, bit)
        a, b = self.w.children[word]
        if length <= self.w.size[a]:
            return self.prefix_switches(a, k, bit, length)
        return self.switches(a, k, bit) + self.prefix_switches(
            b, k, bit, length - self.w.size[a])

    def priority(self, k, block, bit, before):
        """Stable merge key for the next event of child bit after 'before'."""
        child = 2 * block + bit
        counts = self.counts(k - 1, child, before)
        changes = 0
        for v, length in enumerate(counts, child << (k - 1)):
            word = self.streams.get((v, k), 0)
            changes += self.prefix_switches(word, k, bit, length)
        first = self.first.get((k, block), block << k)
        return 2 * changes + (bit != side(first, k))

    def counts(self, k, block, length):
        """Counts in label order for one node, including padded leaves."""
        if not k:
            return (length,)
        if not length:
            return (0,) * (1 << k)
        key = k, block, length
        if key not in self.cache:
            lo, hi = 0, length
            while lo < hi:
                mid = (lo + hi) // 2
                left = self.priority(k, block, 0, mid)
                right = self.priority(k, block, 1, length - mid - 1)
                if left < right:
                    lo = mid + 1
                else:
                    hi = mid
            self.cache[key] = (
                self.counts(k - 1, 2 * block, lo)
                + self.counts(k - 1, 2 * block + 1, length - lo)
            )
        return self.cache[key]

    def select(self, length):
        """Numbers of visits and completed exits, also the last label per node."""
        if length < 0:
            raise ValueError("negative prefix")
        visits = self.counts(self.height, 0, length)
        wanted, last = {}, {}
        for v, count in enumerate(visits):
            if count:
                wanted[v, 0] = count
                last[0, v] = v
        for k in range(1, self.height + 1):
            for block in range(1 << (self.height - k)):
                start = block << k
                here = visits[start:start + (1 << k)]
                total = sum(here)
                if total:
                    prev = self.counts(k, block, total - 1)
                    final = start + next(i for i, x in enumerate(here) if x != prev[i])
                    last[k, block] = final
                    for v, count in enumerate(here, start):
                        exits = count - (v == final)
                        if exits:
                            wanted[v, k] = exits
        return Selection(wanted, last)

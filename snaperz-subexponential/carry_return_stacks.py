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
    return max(1, (size - 1).bit_length())


def side(v, level):
    return (v >> (level - 1)) & 1


def mark(pair, a, b, level):
    """Update the most recent ordered pair crossing in each direction."""
    if a < 0 or b < 0 or side(a, level) == side(b, level):
        return pair
    if side(a, level):
        return pair[0], (a, b)
    return (a, b), pair[1]


def window(visit, k):
    """The height-k checks use k and its child. Keep payload at the top."""
    h = len(visit.previous)

    def trim(fields):
        a = max(k - 2, 0)
        return (-1,) * a + fields[a:k] + (-1,) * (h - k)

    crossings = (CLEAR,) * (k - 1) + (visit.crossings[k - 1],) + (CLEAR,) * (h - k)
    return Visit(visit.value if k == h else None,
                 trim(visit.previous), trim(visit.delayed), crossings)


class Recorder:
    """Online annotations, including the first label at each internal node."""

    def __init__(self, size, split=False):
        self.size = size
        self.split = split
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
        visit = Visit(value, tuple(previous), tuple(delayed), tuple(crossings))
        if self.split:
            for k in range(1, self.height + 1):
                emitted[v, -k if k < self.height else 0] = window(visit, k)
        else:
            emitted[v, 0] = visit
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


class Inconsistent(Exception):
    """The selected prefix is not a correctly annotated path."""


def require(condition):
    if not condition:
        raise Inconsistent


def group_pairs(w, word, project):
    """Group emissions from consecutive pairs by key without expanding the path."""
    memo = {}

    def image(node):
        if not w.children[node]:
            return {}
        if node not in memo:
            a, b = w.children[node]
            result = image(a).copy()
            for key, letter in project(w.at(a, w.size[a] - 1), w.at(b, 0)):
                result[key] = w.join(result.get(key, 0), w.letter(letter))
            for key, suffix in image(b).items():
                result[key] = w.join(result.get(key, 0), suffix)
            memo[node] = result
        return memo[node]

    return image(word)


def compare(w, groups):
    """Keys ending in 0 and 1 designate the two sides of an equality."""
    for key, word in groups.items():
        opposite = key[:-1] + (1 - key[-1],)
        require(opposite in groups and (key[-1] or w.equal(word, groups[opposite])))


class End(NamedTuple):
    delayed: tuple


class Transcript(NamedTuple):
    # Each leaf word has one extra End letter, supplying final exit names.
    rows: dict
    selection: Selection
    recorder: Recorder


def check_stack(v, first, size, now, following, level=None):
    """One leaf's contributions to the crossing and internal-edge tests."""
    final = isinstance(following, End)
    require(len(now.previous) == len(now.delayed) == len(now.crossings) == depth(size))
    if level is not None:
        require(now == window(now, level))
        if level > 1:
            yield ("window", v, level - 1, 1), (now.previous[level - 2], now.delayed[level - 2])
        if level < len(now.previous):
            yield ("window", v, level, 0), (now.previous[level - 1], now.delayed[level - 1])
    for j in range(len(now.previous)) if level is None else (level - 1,):
        k = j + 1
        initial = now.delayed[j] == -1
        a, b = now.previous[j], following.delayed[j]
        require(a == -1 or (0 <= a < size and a >> k == v >> k))
        require(b == -1 or (0 <= b < size and b >> k == v >> k))
        require((a == -1) == (initial and first[k, v >> k] == v))
        if b >= 0:
            yield ("exit", v, k, 0), b

        # In a leaf the child predecessor/successor is implicit.
        u = now.previous[j - 1] if j else (-1 if initial else v)
        z = following.delayed[j - 1] if j else (-1 if final else v)
        before = now.crossings[j]
        after = mark(mark(before, a, v, k), v, b, k)
        enters = a >= 0 and side(a, k) != side(v, k)
        leaves = b >= 0 and side(b, k) != side(v, k)
        require(enters or a == u)
        require(leaves or b == z)
        if u < 0:
            require(before == CLEAR)
        else:
            yield ("edge", k, u, v, 1), (enters, before)
        if z >= 0:
            yield ("edge", k, v, z, 0), (leaves, after)
        if enters:
            yield ("cross", k, a, v, 1), before[side(a, k)]
        if leaves:
            yield ("cross", k, v, b, 0), before[side(v, k)]


def verify(w, size, first, streams, length, split=False):
    """Read T visits and check all annotations. Raise Inconsistent on failure.

    The first labels of nodes already seen are supplied by the online
    recorder. A used node without a known first label is rejected.
    """
    recorder = Recorder(size, split)
    selected = Routes(w, size, first, streams).select(length)
    if split:
        selected.lengths.update({(v, -k): n for (v, s), n in selected.lengths.items()
                                 if s == 0 for k in range(1, recorder.height)})
    rows, groups = {}, {}
    for key, need in selected.lengths.items():
        v, k = key
        require(v < size and need <= w.size[streams.get(key, 0)])
        if k > 0:
            groups["exit", v, k, 1] = w.slice(streams[key], 0, need)
            recorder.exits[key] = w.at(streams[key], need - 1)

    for node, v in selected.last.items():
        k, block = node
        if k:
            start = first.get(node, -1)
            require((0, start) in selected.last and start >> k == block)
            recorder.first[node] = start
            recorder.last[node] = v
            key = v, (-k if split and k < recorder.height else 0)
            end = w.at(streams[key], selected.lengths[v, 0] - 1)
            recorder.pairs[node] = mark(end.crossings[k - 1], end.previous[k - 1], v, k)

    for (v, k), need in selected.lengths.items():
        if k > 0:
            continue
        word = w.slice(streams[v, k], 0, need)
        require(w.at(word, 0).delayed == (-1,) * recorder.height)
        pending = tuple(-1 if recorder.last[j, v >> j] == v else recorder.exits[v, j]
                        for j in range(1, recorder.height + 1))
        padded = w.join(word, w.letter(End(pending)))
        if k == 0:
            rows[v] = padded
        level = (-k or recorder.height) if split else None
        channels = group_pairs(w, padded,
                               lambda r, f: check_stack(v, first, size, r, f, level))
        groups.update(channels)
    compare(w, groups)
    return Transcript(rows, selected, recorder)

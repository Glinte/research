"""Check active particle visits with the neighbor on a star during each idle run."""

from collections import Counter
from typing import NamedTuple

from carry_return_profiles import TreeWalks
from rank_history import D, U


# A star has center -1 and children 0,1,... . The target of a step
# is the child's number for U, the center for D or HOLD for J.
CENTER, HOLD = -1, -2
SAME, RISE, FALL, RESUME = range(4)


class Part(NamedTuple):
    """One vertex's contribution to a segment on the star."""
    kind: int
    first: int
    last: int
    counts: tuple

    def size(self):
        return sum(k for _, k in self.counts)


class Event(NamedTuple):
    """Departure from a profile, with the preceding elapsed idle interval."""
    move: int
    right: int
    after: int
    delay: int
    branch: int
    idle: int
    first: bool
    block: tuple


def contribution(previous, c):
    """Incoming edge relative to the current star, and outgoing motion."""
    if c.idle:
        kind = RESUME
    elif previous.move == U:  # arrival by D
        kind = SAME if c.move == U else FALL
    else:
        kind = RISE if c.move == U else SAME
    target = c.branch if c.move == U else CENTER if c.move == D else HOLD
    return c.first, Part(kind, target, target, ((target, 1),))


def combine(first, second):
    counts = Counter(dict(first.counts))
    counts.update(dict(second.counts))
    return Part(first.kind, first.first, second.last, tuple(sorted(counts.items())))


def star(block, start, kind, end, length):
    """Certify one segment by flow and the direction of the last exits."""
    nodes = dict(block)
    if start not in nodes or nodes[start].kind != kind or len(nodes) != len(block):
        return False
    if tuple(sorted(nodes)) != tuple(v for v, _ in block):
        return False
    if sum(part.size() for part in nodes.values()) != length:
        return False
    flow = Counter({start: 1})
    for v, part in block:
        if v != start and part.kind != SAME:
            return False
        counts = dict(part.counts)
        if part.first not in counts or part.last not in counts:
            return False
        for target, k in part.counts:
            if k <= 0 or (target < 0 if v == CENTER else target not in (CENTER, HOLD)):
                return False
            u = v if target == HOLD else target
            flow[v] -= k
            flow[u] += k
        if v != end and part.last != (end if v == CENTER else CENTER):
            return False
    return flow == Counter({end: 1})


class Groups(NamedTuple):
    starts: bool
    head: Part
    middle: int = 0
    tail: Part | None = None


class Chunks:
    """Summarize labeled groups in word order without expanding them."""

    def __init__(self, words):
        self.w = words
        self.cache = {}

    def join(self, a, b):
        w = self.w
        left = a.middle
        if b.starts:
            if a.tail:
                left = w.join(left, w.letter(a.tail))
            seam = b.head
        else:
            seam = combine(a.tail or a.head, b.head)
            if not a.tail:
                return Groups(a.starts, seam, b.middle, b.tail)
        if b.tail:
            middle = w.join(w.join(left, w.letter(seam)), b.middle)
            return Groups(a.starts, a.head, middle, b.tail)
        return Groups(a.starts, a.head, left, seam)

    def scan(self, x):
        if x not in self.cache:
            if self.w.children[x]:
                a, b = self.w.children[x]
                result = self.join(self.scan(a), self.scan(b))
            else:
                result = Groups(*self.w.value[x])
            self.cache[x] = result
        return self.cache[x]

    def read(self, x):
        if not x:
            return 0
        w = self.w
        parts = self.scan(x)
        if not parts.starts:
            return None
        y = w.letter(parts.head)
        if parts.tail:
            y = w.join(w.join(y, parts.middle), w.letter(parts.tail))
        return y


class TimedWalks(TreeWalks):
    """A record consumes its idle ticks and one active step."""

    def __init__(self, words):
        super().__init__(words)
        self.weights = {0: 0}

    def weight(self, x):
        if x not in self.weights:
            if self.w.children[x]:
                a, b = self.w.children[x]
                result = self.weight(a) + self.weight(b)
            else:
                result = self.w.value[x].idle + 1
            self.weights[x] = result
        return self.weights[x]

    def duration(self, stacks, counts):
        return sum(self.weight(self.w.slice(stacks[v], 0, k)) for v, k in counts.items())

    def through(self, stacks, ticks, origin):
        """Longest prefix fitting in ticks. The verifier checks the idle tail."""
        low, high = 1, min(ticks, sum(self.w.size[x] for x in stacks.values()))
        best = origin, {}, ticks
        while low <= high:
            mid = (low+high)//2
            path = self.read(stacks, mid, origin)
            if path is not None:
                end, counts = path
                rest = ticks-self.duration(stacks, counts)
                if rest >= 0:
                    best, low = (end, counts, rest), mid+1
                    continue
            high = mid-1
        return best

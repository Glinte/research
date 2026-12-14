"""Check active particle visits with the neighbor on a star during each idle run."""

from collections import Counter
from functools import cache
from typing import NamedTuple

from carry_return_profiles import (
    Record, TreeWalks, branches, filter_branch, initial, invalid_letter, left_node, outgoing,
    parent, profiles, recorded, with_branch,
)
from level_history import Check as Projections
from local_history import Predictor, Work
from local_history_words import Words
from rank_history import (
    D, END, F, FAR, J, U, Prefix, Timings, Visit, nested_time, receive_down, send_up,
)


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


def star(block, start, kind, end, length, holds=(HOLD,)):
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
            if k <= 0 or (target < 0 if v == CENTER else target != CENTER and target not in holds):
                return False
            u = v if target in holds else target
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


def center_part(previous, c):
    return contribution(previous, c) if c.move == U else None


def child_part(previous, c):
    return contribution(previous, c) if c.move != U else None


@cache
def at_vertex(v):
    def get(c):
        return dict(c.block).get(v)
    return get


def weighted(c):
    return Visit(c.move, c.right, c.after, c.delay+c.idle)


def wait_length(c):
    return c.idle+1 if c.idle else None


@cache
def receive_return(b, sampled):
    def check(previous, c):
        if previous.move != U or previous.branch != b:
            return None
        if previous.right:
            return FAR, FAR if previous.right == FAR else 0
        # The returning D from a near gap meets the same right child.
        start = b-int(sampled)
        return 1, int(dict(c.block)[start].first == CENTER)
    return check


@cache
def vertices(node, sampled):
    if sampled and node[1] != node[0]:
        return ()
    return (CENTER,) + tuple(b-int(sampled) for b in branches(node) if b >= int(sampled))


@cache
def invalid_pair(i, node, sampled, last):
    def test(previous, c):
        if c.idle < 0 or (i == 1 and (c.idle or c.first)):
            return 1
        if c.idle and (previous.move != U or c.move not in (U, END)):
            return 1
        if c.move != END:
            if c.move == F or invalid_letter(i, node, sampled, last)(c):
                return 1
            if previous.move == U and previous.right == FAR:
                if c.delay < 2:
                    return 1
            elif c.delay:
                return 1
            if i > 1 and not c.first and contribution(previous, c)[1].kind != SAME:
                return 1
        if isinstance(previous, Record) and previous.move == J:
            if c.block or c.idle or c.right or c.branch != len(node)-1:
                return 1
            return None
        if last:
            return 1 if c.block else None

        # Since the incoming active departure this particle was fixed.
        # Either Y was inactive throughout, or it traversed one star.
        if not c.block:
            if c.right != FAR or previous.move == J:
                return 1
            if previous.move == U and previous.right != FAR:
                return 1
            return None
        if c.right == FAR or any(v not in vertices(node, sampled) for v, _ in c.block):
            return 1
        if previous.move == D:
            start, kind = CENTER, RISE
        elif previous.move == U and previous.right:
            if previous.right == FAR:
                return 1
            start, kind = CENTER, RESUME
        else:
            start = previous.branch-int(sampled)
            kind = FALL if previous.move == U else SAME
            if start < 0:
                return 1
        end = CENTER if c.right else c.branch-int(sampled)
        if not star(c.block, start, kind, end, c.idle+1):
            return 1
        if previous.move == J:
            if previous.after != int(dict(c.block)[start].first == CENTER):
                return 1
        return None
    return test


class Verify:
    """Check a prefix of independently timed active particle histories."""

    def __init__(self, words, samples):
        self.w = words
        self.samples = frozenset(samples)
        self.walks = TimedWalks(words)
        self.maps = Projections(words)
        self.chunks = Chunks(words)
        self.times = Timings(words)

    def prefix(self, n, offers, ticks, exclude_return=True, past=None):
        w = self.w
        stacks = [{} for _ in range(n)]
        past = past or {}
        for i, v in past.keys() | offers.keys():
            stacks[i][v] = w.join(past.get((i, v), 0), offers.get((i, v), 0))
        length = ticks + sum(w.size[x] for (i, _), x in past.items() if i == 1)
        if not length:
            return Prefix((0,)*n, {})
        origin = profiles((0,)*n, self.samples)
        data, added = {}, {}
        nodes, tails = [origin[0]], [0]
        for i in range(1, n):
            end, used, idle = self.walks.through(stacks[i], length, origin[i])
            if not used or (i == 1 and idle):
                return None
            nodes.append(end)
            tails.append(idle)
            for v, k in used.items():
                key = i, v
                data[key] = w.slice(stacks[i][v], 0, k)
                count = k-w.size[past.get(key, 0)]
                if count:
                    added[key] = count
        if any(w.size[data.get(key, 0)] < w.size[x] for key, x in past.items()):
            return None
        positions = tuple(i-v[0] for i, v in enumerate(nodes))
        if any(x > y or y > i for i, (x, y) in enumerate(zip(positions, positions[1:]), 1)):
            return None
        if profiles(positions, self.samples) != tuple(nodes):
            return None
        if exclude_return and (not positions[-1] or w.size[data[n-1, origin[-1]]] != 1):
            return None
        if not self.check(data, positions, nodes, tails):
            return None
        return Prefix(positions, added)

    def residual(self, data, nodes, pending=None, parts=(center_part, child_part)):
        """Match complete groups. Only the last one per pair can remain."""
        w, image = self.w, self.maps.image
        give, take = {}, {}
        pending = pending or {}
        for i, v in data.keys() | pending.keys():
            x = data.get((i, v), 0)
            if i+1 < len(nodes):
                for u in vertices(v, i+1 in self.samples):
                    give[i, v, u] = image(x, at_vertex(u))
            if i > 1:
                text = w.join(w.letter(initial(i, v)), x)
                if (i, v) in pending:
                    text = w.join(text, w.letter(pending[i, v]))
                center = self.chunks.read(image(text, parts[0], True))
                child = self.chunks.read(image(text, parts[1], True))
                if center is None or child is None:
                    return None
                sampled = i in self.samples
                take[i-1, left_node(v, sampled), CENTER] = center
                take[i-1, left_node(parent(v), sampled), v.count(v[0])-1] = child
        rest = [[] for _ in nodes]
        for key in give.keys() | take.keys():
            i, v, u = key
            a, b = give.get(key, 0), take.get(key, 0)
            if v == nodes[i] and w.size[b] == w.size[a]+1:
                rest[i].append((u, w.at(b, w.size[a])))
                b = w.slice(b, 0, w.size[a])
            if not w.equal(a, b):
                return None
        return [tuple(sorted(parts)) for parts in rest]

    def check(self, data, positions, nodes, tails):
        rest = self.residual(data, nodes)
        if rest is None:
            return False
        endings = {}
        for i in range(1, len(nodes)):
            last = i+1 == len(nodes)
            right = () if last else nodes[i+1]
            gap = 0 if last else min(2, positions[i+1]-positions[i])
            end = with_branch(Visit(END, gap, 0), right, i+1 in self.samples)
            endings[i] = Event(*end, tails[i], False, rest[i])
        return self.check_edges(data, nodes, endings, invalid_pair, receive_down)

    def check_edges(self, data, nodes, endings, invalid, down):
        """Check motion laws, directed edge lists and excursion durations."""
        w, image = self.w, self.maps.image
        give, take, deferred = {}, {}, set()
        for i, v in data.keys() | set(enumerate(nodes[1:], 1)):
            x = data.get((i, v), 0)
            sampled, last = i+1 in self.samples, i+1 == len(nodes)
            text = w.join(w.letter(initial(i, v)), x)
            if nodes[i] == v:
                text = w.join(text, w.letter(endings[i]))
            if image(text, invalid(i, v, sampled, last), True):
                return False
            if i > 1:
                take[i-1, left_node(v, i in self.samples), "wait"] = image(x, wait_length)
            if last:
                continue
            b = v.count(v[0])-1
            base = parent(v)
            take[i, base, b, "up"] = image(text, down, True)
            give[i, base, b, "down"] = image(x, send_up)
            for edge in branches(v):
                give[i, v, edge, "up"] = image(x, filter_branch(outgoing, edge))
                take[i, v, edge, "down"] = image(text, receive_return(edge, sampled), True)
            inner, outer = self.times.words(image(x, weighted), False)
            if b or not v[0]:
                if inner or outer:
                    return False
            else:
                give[i, base, "delay"] = inner
                give[i, base, "wait"] = outer
            take[i, v, "delay"] = image(x, nested_time)
            if x and nodes[i] == v:
                previous = w.at(x, w.size[x]-1)
                if previous.move == U and previous.right == FAR:
                    deferred.add((i, v, "delay"))

        for key in deferred:
            x = give.get(key, 0)
            if not x:
                return False
            give[key] = w.slice(x, 0, w.size[x]-1)
        return all(w.equal(give.get(key, 0), take.get(key, 0))
                   for key in give.keys() | take.keys())


class ActiveProfiles:
    """Discover the active records, retaining no explicit edge or route words."""

    verifier = Verify

    def __init__(self):
        self.words = Words()
        self.verify = self.verifier(self.words, ())
        self.histories = {}
        self.work = Work()

    def literal(self, row):
        w, walks = self.words, self.verify.walks
        n = len(row)
        samples = self.verify.samples
        after, records = recorded(row, samples)
        nodes = profiles(row, samples)
        data = {key: h.data for key, h in self.histories.items()}
        blocks = self.verify.residual(data, nodes)
        recent = [0]*n
        stacks = [{} for _ in row]
        for (i, v), x in data.items():
            stacks[i][v] = x
            recent[i] += walks.weight(x)
        events = {}
        for i in range(1, n):
            v = nodes[i]
            c = records[i, v]
            if c.move == F:
                continue
            first = i > 1 and records[i-1, nodes[i-1]].move != F
            delay = 0
            x = data.get((i, v), 0)
            last = w.at(x, w.size[x]-1) if x else None
            if (i > 1 and not first) or (last and last.move == U and last.right == FAR):
                time = -1
                if x:
                    before = walks.exits(stacks[i], v, w.size[x]-1, (i,)*len(v))
                    time = walks.duration(stacks[i], before)+last.idle
                if last and last.move == U and last.right == FAR:
                    delay = recent[i]-time
                if i > 1 and not first:
                    first = time < recent[i-1]-1
            idle = recent[1]-recent[i]
            events[i, v] = Event(*c._replace(delay=delay), idle, first, blocks[i])
        return after, events

    def horizon(self, trials):
        return sum(c.length for (i, _), c in trials.items() if i == 1)

    def propose(self, row, after, first):
        w, histories = self.words, self.histories
        trials = {key: c for key, h in histories.items() if (c := h.propose())}
        if any(key not in trials or w.at(histories[key].data, trials[key].start) != c
               for key, c in first.items()):
            return None
        past = {key: h.data for key, h in histories.items()}
        offers = {key: w.slice(past[key], c.start, c.start+c.length)
                  for key, c in trials.items()}
        low = 1
        high = self.horizon(trials)
        frame = Prefix(after, dict.fromkeys(first, 1))
        while low < high:
            mid = (low+high+1)//2
            trial = self.verify.prefix(len(row), offers, mid, past=past)
            if trial is None:
                high = mid-1
            else:
                frame, low = trial, mid
        exhausted = False
        for key, k in frame.counts.items():
            c = trials[key]
            histories[key].copy(c.start, k)
            exhausted |= k == c.length
        self.work.copied += low
        self.work.longest = max(self.work.longest, low)
        return frame.positions, exhausted

    def packed(self, n, samples=()):
        """Count the packed orbit with the chosen set of zero-based sample ranks."""
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.words = Words()
        self.verify = self.verifier(self.words, samples)
        if any(type(s) is not int or s < 0 or s >= n for s in self.verify.samples):
            raise ValueError("samples must be zero-based ranks")
        self.histories = {}
        self.work = Work()
        row = (0,)*n
        while n > 1:
            after, records = self.literal(row)
            if not after[-1]:
                break
            self.work.rounds += 1
            result = self.propose(row, after, records)
            if result is not None:
                row, exhausted = result
                if exhausted:
                    continue
                after, records = self.literal(row)
                if not after[-1]:
                    break
                self.work.conflicts += 1
            for key, c in records.items():
                if key not in self.histories:
                    self.histories[key] = Predictor(self.words)
                self.histories[key].put(c)
            row = after
            self.work.literals += 1

        period = self.work.copied + self.work.literals + 1
        epsilon = 0
        if not period % 2:
            data = {key: h.data for key, h in self.histories.items()}
            middle = self.verify.prefix(n, data, period//2)
            epsilon = int(middle.positions[-1] == n-1)
        return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-n+1)

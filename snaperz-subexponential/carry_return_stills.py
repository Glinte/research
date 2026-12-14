"""Particle movement histories with threshold clocks for consecutive ties."""

from functools import cache
from itertools import pairwise
from typing import NamedTuple

from carry_return_profiles import (
    initial,
    invalid_letter,
    left_node,
    parent,
    profiles,
    recorded,
    with_branch,
)
from carry_return_stars import (
    CENTER,
    FALL,
    HOLD,
    RESUME,
    RISE,
    SAME,
    ActiveProfiles,
    Part,
    combine,
    contribution,
    star,
    vertices,
)
from carry_return_stars import (
    Verify as StarVerify,
)
from rank_history import END, FAR, D, F, J, Prefix, U, Visit

# A HOLD in an idle group has its real multiplicity. A mark in a group
# without idles represents one whole run, with length difference -1, 0 or 1.
MARK = -4
MARKS = MARK-1, MARK, MARK+1


class Move(NamedTuple):
    move: int
    right: int
    after: int
    delay: int
    branch: int
    idle: int
    first: bool
    block: tuple
    # Positive is an explicit run during a left idle group.
    # Otherwise store minus the run length capped at two.
    tag: int


def shift(previous, c):
    """Difference between this J run and the left neighbor's J run."""
    return int(previous.move == U) - int(c.move == D)


def center_part(previous, c):
    if c.move == U:
        if c.tag:
            return True, Part(RISE, c.branch, c.branch, ((c.branch, 1),))
        return contribution(previous, c)
    return None


def child_part(previous, c):
    if not c.tag:
        return contribution(previous, c) if c.move == D else None
    target = HOLD if c.tag > 0 else MARK+shift(previous, c)
    count = max(c.tag, 1)
    kind = FALL if previous.move == U else SAME
    part = Part(kind, target, target, ((target, count),))
    if c.move == D:
        part = combine(part, Part(SAME, CENTER, CENTER, ((CENTER, 1),)))
    return c.first, part


def simple(c, start, kind, end, packed):
    """A possible initial U, one marked J run, and a possible final D."""
    up = int(start == CENTER)
    down = int(end == CENTER)
    shift = int(not packed)-up-down
    holds = min(2, abs(c.tag))
    if holds+shift < 0:
        return False
    mark = int(holds+shift > 0)
    if not star(c.block, start, kind, end, up+down+mark, MARKS):
        return False
    center = sum(p.size() for v, p in c.block if v == CENTER)
    marked = sum(k for v, p in c.block for step, k in p.counts
                 if step == MARK+shift)
    return center == up and marked == mark and (
        sum(k for v, p in c.block if v != CENTER for step, k in p.counts
            if step == CENTER) == down)


@cache
def invalid_pair(i, node, sampled, last):
    def test(previous, c):
        packed = previous.move == J
        if c.idle < 0 or (i == 1 and (c.idle or c.first or c.tag > 0)):
            return 1
        if c.idle and (c.tag or previous.move != U or c.move not in (U, END)):
            return 1
        if c.tag < -2 or (c.tag and (last or c.right == FAR)):
            return 1
        if c.move != END:
            if c.move not in (U, D) or invalid_letter(i, node, sampled, last)(c):
                return 1
            if previous.move == U and previous.right == FAR:
                if c.delay < 2:
                    return 1
            elif c.delay:
                return 1
            if (i > 1 and not c.first and
                    (child_part(previous, c) or center_part(previous, c))[1].kind != SAME):
                return 1
        if last:
            return 1 if c.block else None
        if packed and not c.tag:
            if c.block or c.right or c.branch != len(node)-1:
                return 1
            return None
        if not c.block:
            if c.right != FAR or (previous.move == U and previous.right != FAR):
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
        if c.idle:
            if not star(c.block, start, kind, end, c.idle+1):
                return 1
        elif not simple(c, start, kind, end, packed):
            return 1
        return None
    return test


def receive_down(previous, current):
    if previous.move == D:
        return 0 if current.tag else current.right
    return None


class Shape(NamedTuple):
    tag: int
    left: int | None
    right: tuple | None


class Rung(NamedTuple):
    shape: Shape
    more: bool


def base(previous, c):
    left = shift(previous, c) if c.tag < 0 else None
    right = next(((v, step-MARK) for v, p in c.block
                  for step, _ in p.counts if step in MARKS), None)
    return Rung(Shape(c.tag, left, right), bool(c.tag))


def continued(c):
    return c.shape if c.more else None


def shape(c):
    return c.shape


@cache
def bad_tag(q):
    def check(c):
        t = c.shape.tag
        if t > 0:
            return 1 if t < q or c.more != (t > q) else None
        return 1 if t != -min(q+int(c.more), 2) else None
    return check


@cache
def send(v, delta):
    return lambda c: c.more if c.shape.right == (v, delta) else None


@cache
def take(delta):
    return lambda c: c.more if c.shape.left == delta else None


def flatten(data):
    """Grade-zero words in the format of the profile tree reader."""
    return {(i, v): x for (i, v, q), x in data.items() if not q}


def stacks(n, data):
    result = [{} for _ in range(n)]
    for (i, v), x in flatten(data).items():
        result[i][v] = x
    return result


class Verify(StarVerify):
    """Check all ranks through a common time, allowing an unfinished stay."""

    def extract(self, data, i, v, k):
        """Return elapsed time and selected prefixes on one node."""
        w, image = self.w, self.maps.image
        x = w.slice(data[i, v, 0], 0, k)
        found = {(i, v, 0): x}
        ticks = self.walks.weight(x)
        text = w.join(w.letter(initial(i, v)), x)
        need = w.size[image(image(text, base, True), continued)]
        q = 1
        while need:
            key = i, v, q
            if need > w.size[data.get(key, 0)]:
                return None
            x = found[key] = w.slice(data[key], 0, need)
            ticks += need
            need = w.size[image(x, continued)]
            q += 1
        return ticks, found

    def through(self, i, origin, stack, data, ticks):
        low, high = 1, min(ticks, sum(self.w.size[x] for x in stack.values()))
        best = origin, {}, ticks
        while low <= high:
            mid = (low+high)//2
            path = self.walks.read(stack, mid, origin)
            if path is not None:
                end, counts = path
                rest, found = ticks, {}
                for v, k in counts.items():
                    result = self.extract(data, i, v, k)
                    if result is None:
                        break
                    rest -= result[0]
                    found.update(result[1])
                else:
                    if rest >= 0:
                        best, low = (end, found, rest), mid+1
                        continue
            high = mid-1
        return best

    def recent(self, data, n):
        """Time just after each rank's last movement, zero if none."""
        t = [0]*n
        for (i, _, q), x in data.items():
            t[i] += self.w.size[x] if q else self.walks.weight(x)
        return t

    def previous(self, data, stack, i, v):
        """Time just after the previous movement from this particular node."""
        k = self.w.size[stack.get(v, 0)]
        if not k:
            return -1
        counts = self.walks.exits(stack, v, k-1, (i,)*len(v))
        if counts is None:
            return None
        counts[v] = k
        return sum(self.extract(data, i, u, a)[0] for u, a in counts.items())

    def pending(self, data, row, nodes, t):
        """Classify unfinished intervals and recover their neighbor summaries."""
        stack = stacks(len(row), data)
        recent = self.recent(data, len(row))
        idle, run = [0]*len(row), [0]*len(row)
        ends = {}
        for i in range(1, len(row)):
            left = row[i]-row[i-1]
            rest = t-recent[i]
            if left == 1 and rest:
                return None
            idle[i] = rest if left >= 2 else 0
            run[i] = rest-idle[i]
            if run[i] > len(row)-1-i:
                return None
            tag = run[i] if idle[i-1] else -min(run[i], 2)
            v = nodes[i]
            first = False
            if run[i] and i > 1:
                last = self.previous(data, stack[i], i, v)
                if last is None:
                    return None
                first = last < recent[i-1]
            right = nodes[i+1] if i+1 < len(nodes) else ()
            gap = min(2, row[i+1]-row[i]) if right else 0
            end = with_branch(Visit(END, gap, 0), right, i+1 in self.samples)
            ends[i, v] = Move(*end, idle[i], first, (), tag)
        rest = self.residual(flatten(data), nodes, ends, (center_part, child_part))
        if rest is None:
            return None
        return {i: c._replace(block=rest[i]) for (i, _), c in ends.items()}, run

    def check_levels(self, data, nodes, endings, run):
        """Match all nonempty rungs of each translated pair of run lengths."""
        w, image = self.w, self.maps.image
        give, receive = {}, {}
        primary = flatten(data)
        for i, v in primary.keys() | set(enumerate(nodes[1:], 1)):
            x = primary.get((i, v), 0)
            text = w.join(w.letter(initial(i, v)), x)
            endpoint = nodes[i] == v
            if endpoint:
                text = w.join(text, w.letter(endings[i]))
            tier = image(text, base, True)
            last = w.at(tier, w.size[tier]-1) if endpoint else None
            q = 0
            while tier:
                if i+1 < len(nodes):
                    for u in vertices(v, i+1 in self.samples):
                        if u != CENTER:
                            for d in (-1, 0, 1):
                                if q+d >= 1:
                                    give[i, v, u, d, q+d] = image(tier, send(u, d))
                if i > 1 and q:
                    a = left_node(parent(v), i in self.samples)
                    u = v.count(v[0])-1
                    for d in (-1, 0, 1):
                        receive[i-1, a, u, d, q] = image(tier, take(d))
                q += 1
                following = data.get((i, v, q), 0)
                if endpoint and q <= run[i]:
                    following = w.join(following, w.letter(Rung(last.shape, q < run[i])))
                if following and (q > len(nodes)-1-i or image(following, bad_tag(q))):
                    return False
                if not w.equal(image(tier, continued), image(following, shape)):
                    return False
                tier = following
        return all(w.equal(give.get(k, 0), receive.get(k, 0))
                   for k in give.keys() | receive.keys())

    def prefix(self, n, offers, ticks, exclude_return=True, past=None):
        w = self.w
        past = past or {}
        # At least one particle moves each tick. Otherwise rank one
        # forces a tie, propagating all the way to the forced last D.
        total = ticks+max(self.recent(past, n))
        if not total:
            return Prefix((0,)*n, {})
        data = {k: w.join(past.get(k, 0), offers.get(k, 0)) for k in past.keys() | offers.keys()}
        stack = stacks(n, data)
        origin = profiles((0,)*n, self.samples)
        used, nodes = {}, [origin[0]]
        for i in range(1, n):
            end, part, _ = self.through(i, origin[i], stack[i], data, total)
            used.update(part)
            nodes.append(end)
        added = {k: w.size[x]-w.size[past.get(k, 0)] for k, x in used.items()
                 if w.size[x] > w.size[past.get(k, 0)]}
        if any(w.size[used.get(k, 0)] < w.size[x] for k, x in past.items()):
            return None
        row = tuple(i-v[0] for i, v in enumerate(nodes))
        if any(x > y or y > i for i, (x, y) in enumerate(pairwise(row), 1)):
            return None
        if profiles(row, self.samples) != tuple(nodes):
            return None
        if exclude_return and (not row[-1] or w.size[used.get((n-1, origin[-1], 0), 0)] != 1):
            return None
        terminal = self.pending(used, row, nodes, total)
        if terminal is None:
            return None
        endings, run = terminal
        if not self.check_edges(flatten(used), nodes, endings, invalid_pair, receive_down):
            return None
        if not self.check_levels(used, nodes, endings, run):
            return None
        return Prefix(row, added)


class Movements(ActiveProfiles):
    """Discover movement records and the associated threshold histories."""

    verifier = Verify

    def horizon(self, trials):
        return sum(c.length for c in trials.values())

    def literal(self, row):
        w, verify = self.words, self.verify
        n = len(row)
        samples = verify.samples
        after, records = recorded(row, samples)
        nodes = profiles(row, samples)
        data = {key: h.data for key, h in self.histories.items()}
        stack = stacks(n, data)
        recent = verify.recent(data, n)
        endings, run = verify.pending(data, row, nodes, max(recent))
        events = {}
        for i in range(1, n):
            v = nodes[i]
            c = records[i, v]
            if c.move not in (U, D):
                continue
            e = endings[i]
            x = stack[i].get(v, 0)
            previous = w.at(x, w.size[x]-1) if x else initial(i, v)
            left = records[i-1, nodes[i-1]].move if i > 1 else J
            first = e.first if run[i] else i > 1 and left in (U, D)
            delay = 0
            timed = previous.move == U and previous.right == FAR
            if timed or (not run[i] and not first and i > 1):
                time = verify.previous(data, stack[i], i, v)
                if timed:
                    delay = recent[i]-time+1
                if i > 1 and not run[i]:
                    first = first or time < recent[i-1]
            tag = run[i] if left == F else e.tag
            m = Move(*c._replace(delay=delay), e.idle, first, e.block, tag)
            events[i, v, 0] = m
            profile = base(previous, m).shape
            for q in range(1, run[i]+1):
                events[i, v, q] = Rung(profile, q < run[i])
        return after, events

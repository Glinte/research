"""Particle movement histories with threshold clocks for consecutive ties."""

from functools import cache
from itertools import pairwise
from typing import NamedTuple

from carry_return_profiles import (
    child,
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

# A HOLD in an idle group starts a run and LONG counts its second tick.
# Higher threshold counts are kept in the group's bands. A mark in a group
# without idles represents one whole run, with length difference -1, 0 or 1.
MARK = -4
MARKS = MARK-1, MARK, MARK+1
LONG = -6


class Move(NamedTuple):
    move: int
    right: int
    after: int
    delay: int
    branch: int
    idle: int
    first: bool
    block: tuple
    # Length capped at two, positive exactly during a left idle group.
    tag: int
    bands: tuple = ()


def shift(previous, c):
    """Difference between this J run and the left neighbor's J run."""
    return int(previous.move == U) - int(c.move == D)


def center_part(previous, c):
    if c.move == U:
        if c.tag:
            return True, Part(RISE, c.branch, c.branch, ((c.branch, 1),))
        return contribution(previous, c)
    return None


def child_part(previous, c, detached=False):
    if not c.tag:
        return contribution(previous, c) if c.move == D else None
    target = HOLD if c.tag > 0 or (detached and c.tag == -1) else MARK+shift(previous, c)
    counts = ((LONG, 1), (HOLD, 1)) if c.tag >= 2 else ((target, 1),)
    kind = FALL if previous.move == U else SAME
    part = Part(kind, target, target, counts)
    if c.move == D:
        part = combine(part, Part(SAME, CENTER, CENTER, ((CENTER, 1),)))
    return c.first, part


def simple(c, start, kind, end, packed, detached=False):
    """A possible initial U, one marked J run, and a possible final D."""
    up = int(start == CENTER)
    down = int(end == CENTER)
    shift = int(not packed)-up-down
    holds = abs(c.tag)
    if holds+shift < 0:
        return False
    mark = int(holds+shift > 0)
    target = HOLD if detached and holds+shift == 1 else MARK+shift
    if not star(c.block, start, kind, end, up+down+mark, (target,)):
        return False
    center = sum(p.size() for v, p in c.block if v == CENTER)
    marked = sum(k for v, p in c.block for step, k in p.counts
                 if step == target)
    return center == up and marked == mark and (
        sum(k for v, p in c.block if v != CENTER for step, k in p.counts
            if step == CENTER) == down)


@cache
def invalid_pair(i, node, sampled, last, detached=False):
    def test(previous, c):
        packed = previous.move == J
        if c.idle < 0 or (i == 1 and (c.idle or c.first or c.tag > 0)):
            return 1
        if c.idle and (c.tag or previous.move != U or c.move not in (U, END)):
            return 1
        if abs(c.tag) > 2+detached or (c.tag and (last or c.right == FAR)):
            return 1
        if detached and (c.tag == 1 or c.bands):
            return 1
        if c.bands and (last or not c.idle or not c.block):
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
            if tuple(sorted(dict(c.bands).items())) != c.bands:
                return 1
            length = c.idle+1
            for u, band in c.bands:
                if not band or u not in dict(c.block):
                    return 1
                prev = dict(dict(c.block)[u].counts).get(LONG, 0)
                for k in band:
                    if not 0 < k <= prev:
                        return 1
                    length -= k
                    prev = k
            colors = (HOLD,) if detached else (HOLD, LONG)
            if not star(c.block, start, kind, end, length, colors):
                return 1
        elif not simple(c, start, kind, end, packed, detached):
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
    first: bool = False


def base(previous, c, detached=False):
    left = shift(previous, c) if c.tag < -int(detached) else None
    right = next(((v, step-MARK) for v, p in c.block
                  for step, _ in p.counts if step in MARKS), None)
    return Rung(Shape(c.tag, left, right), bool(c.tag))


def continued(c):
    return c.shape if c.more else None


def shape(c):
    return c.shape


@cache
def bad_tag(q, detached=False):
    def check(c):
        t = c.shape.tag
        if c.first and (q < 2 or t < 2):
            return 1
        if q == 1 and c.more and abs(t) >= 2:
            return None
        return 1 if abs(t) != min(q+int(c.more), 2+detached) else None
    return check


@cache
def send(v, delta):
    return lambda c: c.more if c.shape.right == (v, delta) else None


@cache
def take(delta):
    return lambda c: c.more if c.shape.left == delta else None


def band_item(c):
    """A retained J run, with counts for this and the following threshold."""
    if c.shape.tag >= 2:
        return c.first, Part(0, 0, 0, ((0, 1), (1, int(c.more))))
    return None


def totals(part):
    return tuple(k for _, k in part.counts)


@cache
def band_at(u, q):
    def project(c):
        if not c.idle or u not in dict(c.block):
            return None
        n2 = dict(dict(c.block)[u].counts).get(LONG, 0)
        amounts = (n2,) + dict(c.bands).get(u, ()) + (0,)
        if q <= len(amounts) and amounts[q-2]:
            return amounts[q-2:q]
        return None
    return project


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

    detached = False

    def base(self, previous, c):
        return base(previous, c, self.detached)

    def invalid(self, i, node, sampled, last):
        return invalid_pair(i, node, sampled, last, self.detached)

    def tag(self, length, idle):
        cap = min(length, 2+self.detached)
        return cap if idle and length > int(self.detached) else -cap

    def extract(self, data, i, v, k):
        """Return elapsed time and selected prefixes on one node."""
        w, image = self.w, self.maps.image
        x = w.slice(data[i, v, 0], 0, k)
        found = {(i, v, 0): x}
        ticks = self.walks.weight(x)
        text = w.join(w.letter(initial(i, v)), x)
        need = w.size[image(image(text, self.base, True), continued)]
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
            if q >= 0:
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
            tag = self.tag(run[i], idle[i-1])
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
        return self.complete(data, row, nodes, ends, run)

    def complete(self, data, row, nodes, ends, run):
        rest = self.residual(flatten(data), nodes, ends, (center_part, child_part))
        if rest is None:
            return None
        endings = {i: c._replace(block=rest[i]) for (i, _), c in ends.items()}
        # A marked chunk at threshold q is pending precisely when the
        # previous threshold predicts a positive count for this group.
        # Starting at LONG, recover each next count from the last chunk.
        starts = set()
        for i in range(1, len(row)-1):
            bands = []
            for u, part in rest[i]:
                need = dict(part.counts).get(LONG, 0)
                if not need or u == CENTER:
                    continue
                v = child(nodes[i][int(i+1 in self.samples):], u)
                counts, q = [], 2
                while need:
                    if q > len(row)-2-i:
                        return None
                    z = data.get((i+1, v, q), 0)
                    if v == nodes[i+1] and endings[i+1].tag == 2 and run[i+1] >= q:
                        if need == 1:
                            starts.add((i+1, q))
                        r = Rung(Shape(2, None, None), q < run[i+1], need == 1)
                        z = self.w.join(z, self.w.letter(r))
                    groups = self.chunks.read(self.maps.image(z, band_item))
                    if not groups:
                        return None
                    a, b = totals(self.w.at(groups, self.w.size[groups]-1))
                    if a != need:
                        return None
                    if b:
                        counts.append(b)
                    need, q = b, q+1
                if counts:
                    bands.append((u, tuple(counts)))
            if bands:
                endings[i] = endings[i]._replace(bands=tuple(bands))
        return endings, run, starts

    def target(self, i, v, q, source, u):
        return self.maps.image(source, band_at(u, q))

    def check_levels(self, data, nodes, endings, run, starts):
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
            tier = image(text, self.base, True)
            last = w.at(tier, w.size[tier]-1) if endpoint else None
            q = 0
            while tier:
                if i+1 < len(nodes):
                    for u in vertices(v, i+1 in self.samples):
                        if u != CENTER:
                            for d in (-1, 0, 1):
                                if q+d >= 1+self.detached:
                                    give[i, v, u, d, q+d] = image(tier, send(u, d))
                if i > 1 and q >= 1+self.detached:
                    a = left_node(parent(v), i in self.samples)
                    u = v.count(v[0])-1
                    for d in (-1, 0, 1):
                        receive[i-1, a, u, d, q] = image(tier, take(d))
                    if q >= 2:
                        groups = self.chunks.read(image(tier, band_item))
                        if groups is None:
                            return False
                        source = primary.get((i-1, a), 0)
                        if a == nodes[i-1]:
                            source = w.join(source, w.letter(endings[i-1]))
                        if not w.equal(image(groups, totals), self.target(i, v, q, source, u)):
                            return False
                q += 1
                following = data.get((i, v, q), 0)
                if endpoint and q <= run[i]:
                    r = Rung(last.shape, q < run[i], (i, q) in starts)
                    following = w.join(following, w.letter(r))
                if following and (q > len(nodes)-1-i or image(following, bad_tag(q, self.detached))):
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
        endings, run, starts = terminal
        if not self.check_edges(flatten(used), nodes, endings, self.invalid, receive_down):
            return None
        if not self.check_levels(used, nodes, endings, run, starts):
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
        endings, run, starts = verify.pending(data, row, nodes, max(recent))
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
            tag = verify.tag(run[i], True) if left == F else e.tag
            m = Move(*c._replace(delay=delay), e.idle, first, e.block, tag, e.bands)
            events[i, v, 0] = m
            profile = verify.base(previous, m).shape
            for q in range(1, run[i]+1):
                events[i, v, q] = Rung(profile, q < run[i], (i, q) in starts)
        return after, events

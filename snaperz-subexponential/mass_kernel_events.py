"""Verify active rank gates without listing or timing their skipped ticks."""

from functools import cache
from typing import NamedTuple

from level_history import Check as Projections
from rank_history import D, F, J, U, sweep


LEFT = 0
RIGHT = 1


class Event(NamedTuple):
    neighbor: int
    motion: int
    resume: bool


def events(row):
    """Two separate letters per active cut. Cuts zero and n are sentinels."""
    after, visits = sweep(row)
    active = [0]+[i for (i, _), v in visits.items() if v.move != F]+[len(row)]
    output = {}
    for left, i, right in zip(active, active[1:], active[2:]):
        move = visits[i, row[i]].move
        resume = row[i]-row[i-1] > 1
        output[i, LEFT] = Event(left, move, resume)
        output[i, RIGHT] = Event(right, move, resume)
    return after, output


def common(e):
    return e.motion, e.resume


def invalid_gap(e, following):
    if following.resume and e.motion != D:
        return 1
    return None


@cache
def invalid_incoming(i):
    def test(prev, e):
        p, motion, resume = e
        if not int(i > 1) <= p < i or motion not in (U, D, J):
            return 1
        if p < prev.neighbor-1:
            return 1
        if i == 1 or p < i-1:
            if resume or (motion == U) != (prev.motion == D):
                return 1
        elif resume:
            if motion != U:
                return 1
        elif prev.motion == D and motion == U:
            return 1
        return None

    return test


@cache
def send(h, j):
    def project(prev, e):
        if e.neighbor != j:
            return None
        if j == h+1:
            return e.motion, prev.neighbor > j
        return F, prev.neighbor == h+1

    return project


@cache
def receive(h, j):
    def project(prev, e):
        if e.neighbor != h:
            return None
        if j == h+1:
            if e.resume or prev.motion == D:
                return D, e.resume
            return (U if e.motion == U else J), False
        return F, prev.neighbor == h+1

    return project


@cache
def gap_out(j):
    return lambda e, following: following.resume if e.neighbor == j else None


@cache
def gap_in(h):
    return lambda e, following: following.neighbor == h-1 if e.neighbor == h else None


@cache
def bypass(h):
    """Successor on the first event skipping a newly inactive h+1."""
    def project(prev, e):
        if prev.neighbor == h+1 and e.neighbor > h+1:
            return e.neighbor
        return None

    return project


def before_gap(e, following):
    return e.neighbor if following.resume else None


@cache
def routed(j):
    return lambda e: 1 if e.neighbor == j else None


class Prefix(NamedTuple):
    row: tuple
    counts: dict


class EventCheck:
    """Read proposed histories from the root, using only compressed words."""

    def __init__(self, words):
        self.w = words
        self.maps = Projections(words)
        self.outgoing = cache(self._outgoing)
        self.displacement = cache(self._displacement)

    def _outgoing(self, n, h, x, state):
        """Track the excursion of rank h+1 while cut h+1 is inactive."""
        if self.w.children[x]:
            a, b = self.w.children[x]
            state = self.outgoing(n, h, a, state)
            return None if state is None else self.outgoing(n, h, b, state)
        q, motion, _ = self.w.value[x]
        prev, depth = state
        if not h < q <= n or (h == n-1 and motion == J):
            return None
        if q == h+1:
            if depth and (depth != 1 or motion != D):
                return None
            return q, 0
        if motion == J or (depth and q != prev):
            return None
        depth -= motion
        return (q, depth) if 0 < depth <= n else None

    def _displacement(self, x):
        """Total and minimum displacement over nonempty prefixes."""
        if self.w.children[x]:
            a, b = self.w.children[x]
            u, low = self.displacement(a)
            v, rest = self.displacement(b)
            return u+v, min(low, u+rest)
        k = self.w.value[x].motion
        d = 0 if k == J else k
        return d, d

    def read(self, n, offers, ticks):
        """Read the routed lengths in increasing order, rejecting any shortage."""
        w = self.w
        counts = [0]*n
        counts[1] = ticks
        data = {}
        for i in range(1, n):
            length = counts[i]
            if not 0 < length <= ticks:
                return None
            for side in (LEFT, RIGHT):
                x = offers.get((i, side), 0)
                if w.size[x] < length:
                    return None
                data[i, side] = w.slice(x, 0, length)
            for j in range(i+1, n):
                counts[j] += w.size[self.maps.image(data[i, RIGHT], routed(j))]
        return data

    def prefix(self, n, offers, ticks, exclude_return=True):
        if n < 2 or ticks <= 0:
            raise ValueError("need at least two particles and a positive duration")
        data = self.read(n, offers, ticks)
        if data is None:
            return None
        w, image = self.w, self.maps.image
        row = [0]
        before, after = {}, {}
        active = True
        for i in range(1, n):
            a, b = data[i, LEFT], data[i, RIGHT]
            motion = D if i == n-1 else J
            if (w.at(a, 0) != Event(i-1, motion, False)
                    or w.at(b, 0) != Event(i+1, motion, False)
                    or not w.equal(image(a, common), image(b, common))):
                return None
            tail = w.letter(Event(-1, F, not active))
            for side, other in ((LEFT, i-1), (RIGHT, i+1)):
                word = data[i, side]
                head = w.letter(Event(other, J, False))
                before[i, side] = w.join(head, word)
                after[i, side] = w.join(word, tail)
            if (image(before[i, LEFT], invalid_incoming(i), True)
                    or image(after[i, LEFT], invalid_gap, True)
                    or self.outgoing(n, i, b, (i+1, 0)) is None):
                return None
            active = w.at(b, w.size[b]-1).neighbor == i+1
            end, low = self.displacement(a)
            if exclude_return and i == n-1 and low <= 0:
                return None
            row.append(end)

        for h in range(1, n-1):
            x = image(before[h, RIGHT], bypass(h), True)
            y = image(after[h+1, RIGHT], before_gap, True)
            if not w.equal(x, y):
                return None
            for j in range(h+1, n):
                x = image(before[h, RIGHT], send(h, j), True)
                y = image(before[j, LEFT], receive(h, j), True)
                if not w.equal(x, y):
                    return None
                x = image(after[h, RIGHT], gap_out(j), True)
                y = image(after[j, LEFT], gap_in(h), True)
                if not w.equal(x, y):
                    return None
        return Prefix(tuple(row), {k: w.size[x] for k, x in data.items()})

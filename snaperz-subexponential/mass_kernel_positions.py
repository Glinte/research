"""Active rank words indexed by the sites of departures and crossed edges."""

from dataclasses import dataclass
from functools import cache

from level_history import Check as Projections
from mass_kernel_events import EventHistories, Prefix
from rank_history import D, F, J, U, Walks, sweep


SITE, EDGE, SOURCE = range(3)


@dataclass(frozen=True)
class Route:
    cut: int
    target: int
    base: int = -1


@dataclass(frozen=True)
class Departure:
    move: int
    left: bool
    resume: bool
    prior: Route
    route: Route


@dataclass(frozen=True)
class Edge:
    move: int
    parent: int
    resume: bool


@dataclass(frozen=True)
class Source:
    cut: int
    old: int
    new: int


def routes(row):
    """The next active cut to the right, with its stationary position."""
    n = len(row)
    j = n
    result = [None]*n
    for i in range(n-1, 0, -1):
        target = row[j-1] if j < n else -1
        base = row[i+1]-1 if j > i+1 else -1
        result[i] = Route(j, target, base)
        if row[i]-row[i-1] < 2:
            j = i
    return result


def events(row):
    after, visits = sweep(row)
    before, now = routes(row), routes(after)
    output = {}
    h = 0
    for i in range(1, len(row)):
        move = visits[i, row[i]].move
        if move == F:
            continue
        z, r = row[i], after[i-1]
        resume = row[i]-row[i-1] > 1
        near = h == i-1
        output[i, SITE, z] = Departure(move, near, resume, before[i], now[i])
        parent = visits[h, row[h]].move if near and h else F
        output[i, EDGE, r] = Edge(move, parent, resume)
        output[i, SOURCE, r] = Source(h, r, r) if near else Source(h, row[h], after[h])
        h = i
    return after, output


def step(move):
    return 0 if move == J else move


def arrival(prev):
    # A previous departure from the same site determines the return direction.
    # F marks the initial root, and a synthetic U marks first entry above zero.
    return -prev.move if prev.move in (D, U) else prev.move


@cache
def invalid_site(n, i, z):
    def test(prev, e):
        inc = arrival(prev)
        if e.resume and inc != D:
            return 1
        if e.move == F:  # final virtual arrival
            return None
        if i == 1 and not e.left:
            return 1
        if (e.move not in (U, D, J) or (i == n-1 and e.move == J)
                or (z == i and e.move != U)):
            return 1
        if i == 1 or not e.left:
            if e.resume or (e.move == U) != (inc == D):
                return 1
        elif e.resume:
            if e.move != U:
                return 1
        elif inc == D and e.move == U:
            return 1
        s = z+step(e.move)
        if not 0 <= s <= i:
            return 1
        q = e.route
        if not i < q.cut <= n:
            return 1
        if q.cut == n and q.target != -1:
            return 1
        if q.cut < n and not 0 <= q.target < q.cut:
            return 1
        if q.cut == i+1:
            if q.base != -1 or (q.cut < n and q.target != s):
                return 1
            if e.prior.cut > i+1 and (e.move != D or s != e.prior.base):
                return 1
        else:
            if e.move == J or not s < q.base <= i:
                return 1
            if e.prior.cut == i+1:
                if e.move != U or q.base != z:
                    return 1
            elif e.prior != q:
                return 1
        return None

    return test


@cache
def emit_route(direction):
    return lambda e: e.route if e.move == direction else None


@cache
def take_route(direction):
    return lambda prev, e: e.prior if arrival(prev) == direction else None


@cache
def routed(j):
    return lambda e: 1 if e.route.cut == j else None


@cache
def local_edge(i, fall):
    def project(prev, e):
        if e.move == F or (e.move == U) != fall:
            return None
        parent = F
        if i > 1 and e.left:
            parent = D if arrival(prev) == D else U if e.move == U else J
        return Edge(e.move, parent, e.resume)

    return project


def falling(e):
    return e if e.move == U else None


def other(e):
    return e if e.move != U else None


def invalid_edge(e, following):
    return 1 if (e.move == D) != (following.move == U) else None


def parent_motion(e):
    return e.parent if e.parent != F else None


def direct_resume(e):
    return e.resume if e.parent == D else None


def direct(e):
    return e.parent != F


@cache
def direct_source(i):
    return lambda p: p.cut == i-1


@cache
def invalid_source(i, r):
    def test(prev, p):
        if not (0 if i == 1 else 1) <= p.cut < i or p.cut < prev.cut-1:
            return 1
        if p.cut == i-1:
            if p.old != r or p.new != r:
                return 1
        elif not (0 <= p.old <= p.cut and 0 <= p.new <= p.cut):
            return 1
        return None

    return test


@cache
def opening(h):
    def project(e):
        if e.prior.cut == h+1 and e.route.cut > h+1:
            return e.route.cut, e.route.target
        return None

    return project


def ending(prev, e):
    return (e.prior.cut, e.prior.target) if e.resume else None


@cache
def near_motion(j):
    def project(prev, e):
        if arrival(prev) != F and e.prior.cut == j:
            return arrival(prev)
        return None

    return project


@cache
def closing(j):
    def project(e):
        if e.move == D and e.route.cut == j:
            return e.prior.cut != j
        return None

    return project


@cache
def high(h):
    return lambda e: e if e.cut >= h else None


@cache
def invalid_walk(h):
    def test(prev, e):
        if e.cut == h and e.old != prev.new-int(prev.cut > h):
            return 1
        return None

    return test


@cache
def skipped(j, r, z):
    def project(e):
        if e.route.cut == j and e.route.target == r:
            return z+step(e.move), e.prior.cut < j
        return None

    return project


@cache
def inserted(h, z):
    def project(prev, e):
        if e.cut == h and e.old == z:
            return e.new, prev.cut > h
        return None

    return project


@cache
def leaves_run(h, j, r):
    def project(prev, e):
        if arrival(prev) != F and e.prior.cut == j and e.prior.target == r:
            return e.move == F or e.route.cut == h+1
        return None

    return project


@cache
def last_in_run(h, z):
    def project(e, following):
        if e.cut == h and e.new == z:
            return following.cut > h
        return None

    return project


@cache
def gap_out(j, r):
    def project(prev, e):
        if arrival(prev) != F and e.prior.cut == j and e.prior.target == r:
            return e.resume
        return None

    return project


@cache
def gap_in(h, z):
    def project(e, following):
        if e.cut == h and e.new == z:
            return following.cut == h-1
        return None

    return project


class PositionCheck:
    """Verify active events in separate words for each position."""

    def __init__(self, words):
        self.w = words
        self.maps = Projections(words)
        self.walks = Walks(words)
        self.source_set = cache(self._source_set)

    def _source_set(self, x):
        if self.w.children[x]:
            a, b = self.w.children[x]
            return self.source_set(a) | self.source_set(b)
        return frozenset((self.w.value[x],))

    def read(self, n, offers, ticks):
        """Recover the used words and endpoint by routing counts to the right."""
        w, image = self.w, self.maps.image
        counts = [0]*n
        counts[1] = ticks
        row = [0]
        data = {}
        for i in range(1, n):
            if not 0 < counts[i] <= ticks:
                return None
            stacks = [offers.get((i, SITE, z), 0) for z in range(i+1)]
            found = self.walks.read(stacks, counts[i])
            if found is None:
                return None
            end, used = found
            if end < row[-1]:
                return None
            row.append(end)
            for z, k in enumerate(used):
                if not k:
                    continue
                x = data[i, SITE, z] = w.slice(stacks[z], 0, k)
                for j in range(i+1, n):
                    counts[j] += w.size[image(x, routed(j))]
            rises = [self.walks.count(data.get((i, SITE, z), 0), U) for z in range(i+1)]
            for r in range(i):
                k = used[r]-rises[r]+rises[r+1]
                if not k:
                    continue
                for track in (EDGE, SOURCE):
                    key = i, track, r
                    x = offers.get(key, 0)
                    if w.size[x] < k:
                        return None
                    data[key] = w.slice(x, 0, k)
        return tuple(row), data

    def _local(self, n, row, data):
        """Reassemble each active walk's edge records and adjacent routes."""
        w, image = self.w, self.maps.image
        final = routes(row)
        _, first = events((0,)*n)
        blank = Route(-1, -1)
        full = {}
        for key, e in first.items():
            if key not in data or w.at(data[key], 0) != e:
                return None
        for i in range(1, n):
            for z in range(i+1):
                raw = data.get((i, SITE, z), 0)
                if not raw and z != row[i]:
                    full[i, z] = 0
                    continue
                start = Departure(U if z else F, False, False, blank, blank)
                x = w.join(w.letter(start), raw)
                if z == row[i]:
                    stop = Departure(F, False, z-row[i-1] > 1, final[i], blank)
                    x = w.join(x, w.letter(stop))
                if self.walks.count(raw, F) or image(x, invalid_site(n, i, z), True):
                    return None
                full[i, z] = x
            for z in range(i+1):
                raw = data.get((i, SITE, z), 0)
                for direction in (U, D, J):
                    s = z+step(direction)
                    if 0 <= s <= i:
                        a = image(raw, emit_route(direction))
                        b = image(full[i, s], take_route(direction), True)
                        if not w.equal(a, b):
                            return None
            for r in range(i):
                edge = data.get((i, EDGE, r), 0)
                source = data.get((i, SOURCE, r), 0)
                if edge and (w.at(edge, 0).move == U
                             or (w.at(edge, w.size[edge]-1).move == D) != (row[i] > r)
                             or image(edge, invalid_edge, True)
                             or w.at(source, 0) != Source(i-1, r, r)
                             or image(source, invalid_source(i, r), True)):
                    return None
                if (not w.equal(image(edge, falling), image(full[i, r+1], local_edge(i, True), True))
                        or not w.equal(image(edge, other), image(full[i, r], local_edge(i, False), True))
                        or (i > 1 and not w.equal(image(edge, direct), image(source, direct_source(i))))):
                    return None
        return full

    def _adjacent(self, n, data, full):
        """Test the adjacent gate rule and the handoffs when a cut goes inactive."""
        w, image = self.w, self.maps.image
        for h in range(1, n-1):
            j = h+1
            for r in range(h+1):
                x = data.get((h, SITE, r), 0)
                left = data.get((h, SITE, r-1), 0)
                edge = data.get((j, EDGE, r), 0)
                if (not w.equal(image(x, opening(h)), image(full[j, r+1], ending, True))
                        or not w.equal(image(full[h, r], near_motion(j), True), image(edge, parent_motion))
                        or not w.equal(image(left, closing(j)), image(edge, direct_resume))):
                    return False
        return True

    def _links(self, n, data, full):
        """Certify the chronological predecessor interleaving at each target site."""
        w, image = self.w, self.maps.image
        terminal = w.letter(Source(n, -1, -1))
        for j in range(2, n):
            for r in range(j):
                source = data.get((j, SOURCE, r), 0)
                if not source:
                    continue
                # The total input count at j was routed in read(). Matching
                # each requested link leaves no unrequested link to check.
                positions = {}
                for e in self.source_set(source):
                    positions.setdefault(e.cut, set()).update((e.old, e.new))
                tail = w.join(source, terminal)
                for h, sites in positions.items():
                    direct_link = h == j-1
                    if not direct_link:
                        x = image(source, high(h))
                        if image(x, invalid_walk(h), True):
                            return False
                        end = w.join(x, terminal)
                    for z in sites:
                        if not w.equal(image(full[h, z], gap_out(j, r), True),
                                       image(tail, gap_in(h, z), True)):
                            return False
                        if direct_link:
                            continue
                        raw = data.get((h, SITE, z), 0)
                        if (not w.equal(image(raw, skipped(j, r, z)), image(x, inserted(h, z), True))
                                or not w.equal(image(full[h, z], leaves_run(h, j, r), True),
                                               image(end, last_in_run(h, z), True))):
                            return False
        return True

    def prefix(self, n, offers, ticks, exclude_return=True):
        if n < 2 or ticks <= 0:
            raise ValueError("need at least two particles and a positive duration")
        found = self.read(n, offers, ticks)
        if found is None:
            return None
        row, data = found
        if exclude_return and (not row[-1] or self.w.size[data.get((n-1, SITE, 0), 0)] != 1):
            return None
        full = self._local(n, row, data)
        if full is None or not self._adjacent(n, data, full) or not self._links(n, data, full):
            return None
        return Prefix(row, {k: self.w.size[x] for k, x in data.items()})


class PositionHistories(EventHistories):
    """Discover the site, edge and source words from the packed root."""

    emit = staticmethod(events)
    checker = PositionCheck
    clocks = ((1, EDGE, 0), (1, SOURCE, 0))

    def _last_position(self, n, data, ticks):
        row, _ = self.verify.read(n, data, ticks)
        return row[-1]

"""Separate arrivals and departures in the active position verifier."""

from dataclasses import dataclass
from functools import cache
from operator import attrgetter
from typing import NamedTuple

import mass_kernel_positions as pos
from mass_kernel_positions import D, EDGE, F, J, SITE, SOURCE, U, Route, Source

ARRIVE, PARENT, GAP, DIRECT = range(3, 7)


@dataclass(frozen=True)
class Out:
    move: int
    route: Route


@dataclass(frozen=True)
class In:
    move: int
    prior: Route


@dataclass(frozen=True)
class Choice:
    move: int
    left: bool


@dataclass(frozen=True)
class Gap:
    cut: int
    target: int
    resume: bool


@dataclass(frozen=True)
class Crossing:
    upper: bool
    direct: bool


@dataclass(frozen=True)
class Link:
    parent: int
    resume: bool


def events(row):
    after, raw = pos.events(row)
    result = {}
    for (i, track, z), e in raw.items():
        if track == SITE:
            result[i, SITE, z] = Out(e.move, e.route)
            result[i, ARRIVE, z] = In(e.move, e.prior)
            result[i, PARENT, z] = Choice(e.move, e.left)
            result[i, GAP, z] = Gap(e.prior.cut, e.prior.target, e.resume)
        elif track == EDGE:
            result[i, EDGE, z] = Crossing(e.move == U, i == 1 or e.parent != F)
            if e.parent != F:
                result[i, DIRECT, z] = Link(e.parent, e.resume)
        else:
            result[i, SOURCE, z] = e
    return after, result


move = attrgetter('move')
direct = attrgetter('direct')
parent = attrgetter('parent')
resume = attrgetter('resume')


def direct_link(e):
    return 1 if e.direct else None


def prior(e):
    return e.prior.cut, e.prior.target


def target(e):
    return e.cut, e.target


def ending(e):
    return target(e) if e.resume else None


@cache
def gap_at(j, r):
    return lambda e: e.resume if e.cut == j and e.target == r else None


@cache
def bad_output(n, i, z):
    def invalid(e):
        q = e.route
        s = z+pos.step(e.move)
        if not i < q.cut <= n:
            return 1
        if q.cut == n and q.target != -1:
            return 1
        if q.cut < n and not 0 <= q.target < q.cut:
            return 1
        if q.cut == i+1:
            if q.base != -1 or (q.cut < n and q.target != s):
                return 1
        elif e.move == J or not s < q.base <= i:
            return 1
        return None
    return invalid


@cache
def bad_choice(n, i, z):
    def invalid(prev, e):
        if (e.move not in (U, D, J) or not 0 <= z+pos.step(e.move) <= i
                or (i == n-1 and e.move == J) or (z == i and e.move != U)
                or (i == 1 and not e.left)):
            return 1
        if i == 1 or not e.left:
            if (e.move == U) != (pos.arrival(prev) == D):
                return 1
        return None
    return invalid


@cache
def incoming(i):
    def edge(prev, e):
        a = F
        if i > 1 and e.left:
            a = D if pos.arrival(prev) == D else U if e.move == U else J
        return pos.Edge(e.move, a, a == D and e.move == U)
    return edge


def before_skip(e):
    return e.prior if e.prior.base >= 0 else None


@cache
def stay_in(z):
    def test(e):
        if e.move == D and e.prior.base == z+1:
            return False
        return before_skip(e) or False
    return test


@cache
def stay_out(z):
    def test(e):
        if e.route.base < 0 or (e.move == U and e.route.base == z):
            return False
        return e.route
    return test


@cache
def new_skip(z):
    def test(e):
        if e.move == U and e.route.base == z:
            return e.route.cut, e.route.target
        return None
    return test


@cache
def direct_rises(r):
    def select(e):
        if e.move == D and (e.prior.base < 0 or e.prior.base == r):
            return e.prior.base == r
        return None
    return select


def closure(e):
    return e.resume if e.parent == D else None


def upper(e):
    return e.parent == U or e.resume


def direct_upper(e):
    return e.upper if e.direct else None


@cache
def requested(high):
    def send(e):
        if e.parent != F and (e.move == U) == high:
            return Link(e.parent, e.resume)
        return None
    return send


@cache
def provided(high):
    return lambda e: e if upper(e) == high else None


def double_upper(e, following):
    return 1 if e.upper and following.upper else None


def lower_step(e, following):
    return Choice(D if following.upper else J, e.direct) if not e.upper else None


def upper_step(e):
    return Choice(U, e.direct) if e.upper else None


def lower_choice(e):
    return e if e.move != U else None


def upper_choice(e):
    return e if e.move == U else None


@cache
def skipped(j, r, z):
    def visit(e):
        if e.route.cut == j and e.route.target == r:
            return z+pos.step(e.move), e.route.base == z
        return None
    return visit


@cache
def last(j, r, z):
    def visit(prev, e):
        if pos.arrival(prev) != F and e.prior.cut == j and e.prior.target == r:
            return e.move == F or (e.move == D and e.prior.base == z+1)
        return None
    return visit


class Full(NamedTuple):
    arrivals: int
    requests: int
    gaps: int


class BranchCheck(pos.PositionCheck):
    def read(self, n, offers, ticks):
        found = super().read(n, offers, ticks)
        if found is None:
            return None
        row, data = found
        w = self.w
        for (i, kind, z), word in list(data.items()):
            if kind == SITE:
                length = w.size[word]
                tracks = (ARRIVE, PARENT, GAP)
            elif kind == EDGE and i > 1:
                length = w.size[self.maps.image(word, direct_link)]
                tracks = (DIRECT,)
            else:
                continue
            for t in tracks:
                key = i, t, z
                x = offers.get(key, 0)
                if w.size[x] < length:
                    return None
                if length:
                    data[key] = w.slice(x, 0, length)
        return row, data

    def _local(self, n, row, data):
        w, image, equal = self.w, self.maps.image, self.w.equal
        final = pos.routes(row)
        _, first = events((0,)*n)
        if any(key not in data or w.at(data[key], 0) != e for key, e in first.items()):
            return None
        full = {}
        for i in range(1, n):
            for z in range(i+1):
                a, b, c, g = (data.get((i, t, z), 0) for t in (ARRIVE, SITE, PARENT, GAP))
                if not a and z != row[i]:
                    full[i, z] = Full(0, 0, 0)
                    continue
                initial = U if z else F
                x = w.join(w.letter(Choice(initial, False)), c)
                request = image(x, incoming(i), True)
                if (not equal(image(a, move), image(b, move))
                        or not equal(image(c, move), image(b, move))
                        or image(b, bad_output(n, i, z))
                        or image(x, bad_choice(n, i, z), True)
                        or not equal(image(a, stay_in(z)), image(b, stay_out(z)))
                        or not equal(image(a, prior), image(g, target))
                        or not equal(image(request, resume), image(g, resume))):
                    return None
                arrivals = w.join(w.letter(In(initial, Route(-1, -1))), a)
                if not z:
                    g = w.slice(g, 1, w.size[g])  # initial visit is not an arrival
                if z == row[i]:
                    inactive = z-row[i-1] > 1
                    if inactive and pos.arrival(w.at(x, w.size[x]-1)) != D:
                        return None
                    arrivals = w.join(arrivals, w.letter(In(F, final[i])))
                    g = w.join(g, w.letter(Gap(final[i].cut, final[i].target, inactive)))
                full[i, z] = Full(arrivals, request, g)
            for z in range(i+1):
                raw = data.get((i, SITE, z), 0)
                for direction in (U, D, J):
                    s = z+pos.step(direction)
                    if 0 <= s <= i:
                        a = image(raw, pos.emit_route(direction))
                        b = image(full[i, s].arrivals, pos.take_route(direction), True)
                        if not equal(a, b):
                            return None
            for r in range(i):
                edge = data.get((i, EDGE, r), 0)
                source = data.get((i, SOURCE, r), 0)
                last_edge = w.join(edge, w.letter(Crossing(row[i] > r, False)))
                if edge and (w.at(edge, 0).upper or image(last_edge, double_upper, True)
                             or w.at(source, 0) != Source(i-1, r, r)
                             or image(source, pos.invalid_source(i, r), True)):
                    return None
                if (not equal(image(edge, upper_step), image(data.get((i, PARENT, r+1), 0), upper_choice))
                        or not equal(image(last_edge, lower_step, True),
                                     image(data.get((i, PARENT, r), 0), lower_choice))
                        or not equal(image(edge, direct), image(source, pos.direct_source(i)))):
                    return None
        return full

    def _adjacent(self, n, data, full):
        image, equal = self.maps.image, self.w.equal
        for h in range(1, n-1):
            j = h+1
            for r in range(h+1):
                raw = data.get((h, SITE, r), 0)
                left = data.get((h, ARRIVE, r-1), 0)
                edge = data.get((j, EDGE, r), 0)
                links = data.get((j, DIRECT, r), 0)
                if (not equal(image(raw, new_skip(r)), image(full[j, r+1].gaps, ending))
                        or not equal(image(full[h, r].arrivals, pos.near_motion(j), True), image(links, parent))
                        or not equal(image(left, direct_rises(r)), image(links, closure))
                        or not equal(image(links, upper), image(edge, direct_upper))):
                    return False
                for bit in (False, True):
                    if not equal(image(links, provided(bit)), image(full[j, r+bit].requests, requested(bit))):
                        return False
        return True

    def _links(self, n, data, full):
        w, image = self.w, self.maps.image
        terminal = w.letter(Source(n, -1, -1))
        for j in range(2, n):
            for r in range(j):
                source = data.get((j, SOURCE, r), 0)
                if not source:
                    continue
                positions = {}
                for e in self.source_set(source):
                    positions.setdefault(e.cut, set()).update((e.old, e.new))
                tail = w.join(source, terminal)
                for h, sites in positions.items():
                    direct_link = h == j-1
                    if not direct_link:
                        x = image(source, pos.high(h))
                        if image(x, pos.invalid_walk(h), True):
                            return False
                        end = w.join(x, terminal)
                    for z in sites:
                        if not w.equal(image(full[h, z].gaps, gap_at(j, r)),
                                       image(tail, pos.gap_in(h, z), True)):
                            return False
                        if direct_link:
                            continue
                        raw = data.get((h, SITE, z), 0)
                        if (not w.equal(image(raw, skipped(j, r, z)), image(x, pos.inserted(h, z), True))
                                or not w.equal(image(full[h, z].arrivals, last(j, r, z), True),
                                               image(end, pos.last_in_run(h, z), True))):
                            return False
        return True


class Branches(pos.PositionHistories):
    emit = staticmethod(events)
    checker = BranchCheck

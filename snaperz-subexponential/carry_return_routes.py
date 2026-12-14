"""Active cuts with no neighbor names. See carry-return-routes.md."""

from functools import cache
from dataclasses import dataclass
from operator import attrgetter

from mass_kernel_events import (
    D, F, GATE, J, LEFT, RIGHT, U, EventCheck, EventHistories, Gate, Prefix,
    events, invalid_gap, invalid_gate, receive_near, send_near,
)

# (i, LEFT) and (i, RIGHT) are motion with one adjacency bit.
# (h, TO, j) filters on successor >= j and (j, FROM, h) on h <= predecessor < j-1.
TO, FROM = 3, 4
OPEN, RESUME = 2, 1


@dataclass(frozen=True)
class Side:
    motion: int
    direct: bool


@dataclass(frozen=True)
class Route:
    hit: bool
    tag: int


@dataclass(frozen=True)
class Entry:
    level: int
    start: bool


def routed_events(row):
    after, raw = events(row)
    n = len(row)
    result = {}
    for i in range(1, n):
        if (i, GATE) not in raw:
            continue
        p, q, e = raw[i, LEFT], raw[i, RIGHT].neighbor, raw[i, GATE]
        result[i, LEFT] = Side(e.motion, e.left)
        result[i, RIGHT] = Side(e.motion, e.right)
        result[i, TO, i+1] = Route(e.right, int(e.resume))
        if not e.right:
            tag = OPEN if row[i+1]-row[i] <= 1 else int(e.resume)
            for j in range(i+2, min(q, n-1)+1):
                result[i, TO, j] = Route(q == j, tag)
        if not e.left:
            start = row[i-1]-row[i-2] <= 1
            for h in range(1, p+1):
                result[i, FROM, h] = Entry(min(2, p-h), start)
    return after, result


motion = attrgetter('motion')
direct = attrgetter('direct')
indicator = attrgetter('hit')
start = attrgetter('start')
tag = attrgetter('tag')


def resuming(e):
    return int(e.resume)


def bad_near(e):
    return 1 if e.tag not in (0, 1) else None


def not_direct(e):
    return 1 if not e.direct else None


def bad_level(e):
    return 1 if e.level not in (0, 1, 2) else None


def not_first(e):
    return 1 if e.level else None


def starts_route(e):
    return e.tag == OPEN if e.hit else None


def started(prev, e):
    return 1 if prev.hit and not e.hit else None


def outgoing(e):
    return Gate(e.motion, False, e.direct, False)


@cache
def incoming(i):
    def make(prev, e):
        resume = i > 1 and e.direct and prev.motion == D and e.motion == U
        return Gate(e.motion, e.direct, False, resume)
    return make


def hit(e):
    return 1 if e.hit else None


def openings(prev, e):
    if not e.hit:
        return OPEN if prev.hit else e.tag


def continuing(e):
    return e.tag if not e.hit else None


def changed(prev, e):
    if e.tag != OPEN and (prev is None or prev.hit != e.hit):
        return 1


def skipping(e):
    return e.hit if e.tag == OPEN else None


def before_wait(e, nxt):
    return e.hit if nxt.tag == RESUME else None


def drops(e, nxt):
    return nxt.tag == RESUME if e.hit else None


def from_near(prev, e):
    return prev.direct if not e.direct else None


def into_far(e, nxt):
    return not nxt.direct if e.direct else None


def from_above(prev, e):
    return prev.level == 1 if e.level == 0 else None


def into_lower(e, nxt):
    return nxt.level == 0 if e.level == 1 else None


def invalid_lower(prev, e):
    if e.level == 0 and (e.start or prev.level == 2):
        return 1


def lift(e):
    return (e.level == 1, e.start) if e.level else None


def lower(e):
    return e.level == 0, e.start


class RouteCheck(EventCheck):
    """The ordinary gate checks plus two opposite threshold filtrations."""

    def read(self, n, offers, ticks):
        data = {}
        w = self.w

        def take(key, length):
            word = offers.get(key, 0)
            if w.size[word] < length:
                return False
            if length:
                data[key] = w.slice(word, 0, length)
            return True

        counts = [0]*n
        counts[1] = ticks
        links = {}
        for i in range(1, n):
            length = counts[i]
            if not 0 < length <= ticks:
                return None
            if not take((i, LEFT), length) or not take((i, RIGHT), length):
                return None
            total = 0
            for h in range(i-2, 0, -1):
                total += links[h, i]
                if not take((i, FROM, h), total):
                    return None
            for j in range(i+1, max(n, i+2)):
                key = i, TO, j
                if not take(key, length):
                    return None
                if j < n:
                    links[i, j] = w.size[self.maps.image(data.get(key, 0), hit)]
                    counts[j] += links[i, j]
                    length -= links[i, j]
        return data

    def prefix(self, n, offers, ticks, exclude_return=True):
        if n < 2 or ticks <= 0:
            raise ValueError("need at least two particles and a positive duration")
        data = self.read(n, offers, ticks)
        if data is None:
            return None
        w, image, equal = self.w, self.maps.image, self.w.equal

        def before(x, marker):
            return w.join(w.letter(marker), x)

        def after(x, marker):
            return w.join(x, w.letter(marker))

        row = [0]
        send, receive, forward = {}, {}, {}
        active = True
        dummy = Entry(2, False)
        for i in range(1, n):
            x, y = data[i, LEFT], data[i, RIGHT]
            near = data[i, TO, i+1]
            first = D if i == n-1 else J
            if (w.at(x, 0) != Side(first, True) or w.at(y, 0) != Side(first, True)
                    or image(near, bad_near)
                    or (i <= 2 and image(x, not_direct))
                    or (i == n-1 and image(y, not_direct))):
                return None
            a = image(before(x, Side(J, True)), incoming(i), True)
            b = image(y, outgoing)
            receive[i] = before(a, Gate(J, True, True, False))
            send[i] = before(b, Gate(J, True, True, False))
            if (not equal(image(x, motion), image(y, motion))
                    or not equal(image(a, resuming), image(near, tag))
                    or not equal(image(y, direct), image(near, indicator))
                    or image(receive[i], invalid_gate(i), True)
                    or image(after(a, Gate(F, False, False, not active)), invalid_gap, True)
                    or self.outgoing(n, i, b, 0) is None):
                return None
            end, low = self.displacement(a)
            if exclude_return and i == n-1 and low <= 0:
                return None
            row.append(end)
            forward[i, i+1] = after(near, Route(False, int(not active)))
            tags = image(before(near, Route(True, 0)), openings, True)
            reaches = not w.at(near, w.size[near]-1).hit
            for j in range(i+2, n):
                word = data.get((i, TO, j), 0)
                if (not equal(tags, image(word, tag))
                        or image(before(word, None), changed, True)):
                    return None
                forward[i, j] = after(word, Route(False, int(reaches and not active)))
                reaches = reaches and not w.at(word, w.size[word]-1).hit
                tags = image(word, continuing)
            active = w.at(near, w.size[near]-1).hit

        for j in range(2, n):
            x = data[j, LEFT]
            if (not equal(image(send[j-1], send_near, True),
                          image(receive[j], receive_near, True))
                    or not equal(image(forward[j-1, j], drops, True),
                                 image(after(x, Side(F, True)), into_far, True))):
                return None
            if j == 2:
                continue
            if not equal(image(data.get((j, FROM, 1), 0), start),
                         image(before(x, Side(J, True)), from_near, True)):
                return None
            for h in range(j-2, 0, -1):
                word = data.get((j, FROM, h), 0)
                if image(word, bad_level):
                    return None
                if h == j-2:
                    if image(word, not_first):
                        return None
                    starts = image(word, start)
                else:
                    upper = data.get((j, FROM, h+1), 0)
                    if (not equal(image(word, lift), image(upper, lower))
                            or image(before(word, dummy), invalid_lower, True)):
                        return None
                    starts = image(before(word, dummy), from_above, True)
                lower_word = data.get((j, FROM, h-1), 0)
                routed = data.get((h, TO, j), 0)
                if (not equal(starts, image(routed, starts_route))
                        or not equal(image(routed, skipping), image(forward[h+1, j], before_wait, True))
                        or (h > 1 and not equal(image(forward[h, j], drops, True),
                                                image(after(lower_word, dummy), into_lower, True)))):
                    return None
        # The last switch to a farther route has only the sentinel as a choice.
        if n > 2:
            x = data[n-2, TO, n-1]
            if (w.size[image(before(x, Route(True, 0)), started, True)]
                    != w.size[image(forward[n-1, n], before_wait, True)]):
                return None
        return Prefix(tuple(row), {k: w.size[x] for k, x in data.items()})


class Routes(EventHistories):
    emit = staticmethod(routed_events)
    checker = RouteCheck
    clocks = ((1, LEFT), (1, RIGHT), (1, TO, 2))

    def _last_position(self, n, data, ticks):
        return self.verify.prefix(n, data, ticks).row[-1]

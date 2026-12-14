"""Count with separate clocks, actions and one-bit gap thresholds."""

from functools import cache
from typing import NamedTuple

import idle_edges
import idle_history
from carry_return_gaps import (
    DROP, WALK, Discharges, Frame, Groups, Run, Walks, _Wrong, at_site, expected_life,
    lifetime, require,
)
from level_history import Check as Projections


GAIN = 1
TIME, DELAY, MASS, BASE, PENDING, MASK = range(3, 9)


def initial(n):
    return (idle_history.Tail(n),) + (idle_history.Tail(0),)*(n-1)


def motion(action):
    left, give = action
    return 1 if give else -left


def colors(i, n):
    return (*range(i+2, n), n+1)


def advance(tails):
    n = len(tails)
    after, events = idle_edges.advance(tails)
    data = {}
    nearest = n+1
    for i in reversed(range(n)):
        t = tails[i]
        if not t.x:
            continue
        left = int(i > 0 and tails[i-1].x > 0)
        if left and not t.idle:
            data[i, PENDING] = 1
        elif not left and nearest == i+1:
            data[i, PENDING] = 0
        if nearest > i+1:
            action = left, int(t.x > 1)
            data[i, DROP] = action
            data[i, GAIN] = events[i, 1]
            for j in range(2, 6):
                if (i, j) in events:
                    data[i, j+1] = events[i, j]
            data[nearest, WALK] = move = motion(action)
            for k in colors(i, n):
                data[i, MASK+k] = move, int(nearest == k)
                if nearest == k:
                    break
        nearest = i
    return after, data


def invalid_action(action):
    return 1 if any(b not in (0, 1) for b in action) else None


def left(action):
    return action[0]


def wakes(action):
    return action[0] if action[1] else None


def closes(action):
    return action[1] if action[0] else None


def piece(gain):
    l, c = gain
    return Run(0, c+1-l, l, 1 if l else None)


@cache
def check_span(n):
    def invalid(event):
        return 1 if event[1] >= n else None
    return invalid


@cache
def projection(mass, column):
    def out(a, b):
        flag, positive = (a[0], b[1]) if mass else (b[0], a[1])
        if column == 0:
            return flag if positive else None
        return positive if flag == (column == 1) else None
    return out


def invalid_mark(mark):
    return 1 if mark[1] not in (0, 1) else None


def tagged(mark):
    return mark[0]


def present(mark):
    return mark[0] if mark[1] else None


def later(mark):
    return mark[0] if not mark[1] else None


def up(mark):
    return mark[1] if mark[0] == 1 else None


def down(mark):
    return mark[1] if mark[0] == -1 else None


def changes(a, b):
    return 1 if a[0] != 1 and a[1] != b[1] else None


@cache
def wakes_empty(empty):
    def read(run):
        return int(run.zeros > 0 or (not run.ones and empty))
    return read


class Site(NamedTuple):
    actions: int
    gains: int
    masks: dict
    flux: int
    pending: int
    span: int
    send: tuple
    receive: tuple


class Verify:
    """Check moving frontiers and the two independent pairs of run lists."""

    def __init__(self, words):
        self.w = w = words
        self.maps = Projections(w)
        self.groups = Groups(w)
        self.walks = Walks(w)
        self.local = {}

        @cache
        def expansion(gains):
            if not gains:
                return 0
            if w.children[gains]:
                return w.join(*(expansion(a) for a in w.children[gains]))
            l, c = w.value[gains]
            return w.build([0]*c+[1]*l)

        self.expansion = expansion

    def same(self, a, b):
        require(self.w.equal(a, b))

    def pending(self, take, i, gains, span):
        w = self.w
        fixed = self.expansion(gains)
        start = w.size[fixed]
        self.same(take((i, PENDING), start), fixed)
        for j in range(span):
            x = take((i, PENDING), start+j+1)
            b = w.at(x, start+j)
            require(b in (0, 1))
            if b:
                return j
        return span

    def clocks(self, n, i, take, actions, g, unique):
        w, image = self.w, self.maps.image
        local = self.local[n]
        seq = w.join(w.letter((int(i > 0), 0)), actions)
        send, receive, total = [], [], []
        for j in range(2):
            flag, on, off = (image(seq, projection(j, t), True) for t in range(3))
            k = take((i, TIME+2*j), w.size[flag])
            m = take((i, DELAY+2*j), w.size[on])
            _, (labels, marked_out, plain_out, sent, roots) = local.runs(k, None)
            _, (inc, status, nonzero, received) = local.marked(m, None)
            marked_c, plain, positive = g[2+3*j:5+3*j]
            self.same(flag, labels)
            self.same(on, status)
            self.same(off, plain)
            self.same(marked_c, inc)
            self.same(positive, plain_out)
            self.same(nonzero, marked_out)
            if j == 0:
                require(not image(k, check_span(n-i)))
            elif not i and unique:
                require((w.size[roots] == 1) if n > 1 else w.size[actions] == 1)
            send.append(sent)
            receive.append(received)
            total.append(local.duration(k))
        return tuple(send), tuple(receive), total

    def thresholds(self, n, i, take, visits, actions):
        w, image = self.w, self.maps.image
        masks = {}
        remaining = image(actions, motion)
        for k in colors(i, n):
            mask = masks[k] = take((i, MASK+k), w.size[remaining])
            require(not image(mask, invalid_mark))
            self.same(image(mask, tagged), remaining)
            self.same(image(mask, present), visits[k])
            remaining = image(mask, later)
        require(not remaining)
        return masks

    def site(self, n, i, take, visits, both, unique):
        w, image = self.w, self.maps.image
        length = sum(w.size[x] for x in visits.values())
        actions = take((i, DROP), length)
        require(not image(actions, invalid_action))
        gains = take((i, GAIN), length)
        _, g = self.local[n].gain(gains, (int(i > 0), i == 0))
        self.same(g[0], image(actions, left))
        send, receive, total = self.clocks(n, i, take, actions, g, unique)
        span = both-total[0]
        require(0 <= span < n-i)
        if span:
            require(actions and w.at(actions, length-1)[1])
        c = self.pending(take, i, gains, span)
        masks = self.thresholds(n, i, take, visits, actions)
        empty_left = w.size[g[1]]-w.size[image(actions, closes)]+c
        return Site(actions, gains, masks, total[1]-both, c, span, send, receive), empty_left

    def compare_masks(self, n, i, x, y, after):
        # Append an abstract upward step for an unfinished empty Y block.
        w, image = self.w, self.maps.image
        for k, tags in x.masks.items():
            if after >= k:
                tags = w.join(tags, w.letter((1, int(after == k))))
            require(not image(tags, changes, True))
            wanted = (image(y.actions, closes) if k == i+2 and k < n
                      else image(y.masks[k], down))
            self.same(image(tags, up), w.join(w.letter(int(k == n+1)), wanted))

    def transfers(self, x, y, tail):
        w = self.w
        # The final B may lack its next discharge. Its wait is the pending span.
        last_b = x.actions and w.at(x.actions, w.size[x.actions]-1)[1]
        outgoing = x.send[0]
        if last_b:
            outgoing = w.join(outgoing, w.letter(x.span))
        duration, first = y.receive
        if tail.x:
            require(last_b)
            duration = w.join(duration, w.letter(tail.idle))
            if tail.fresh:
                first = w.join(first, w.letter(tail.x-tail.gains))
        self.same(outgoing, duration)
        self.same(x.send[1], first)

    def intervals(self, y, tail):
        finish = Run(0, tail.gains, tail.idle, 0) if tail.x else None
        return self.groups.word(self.maps.image(y.gains, piece), finish)

    def adjacent(self, n, i, x, y, prev, tail, after, walk):
        image = self.maps.image
        self.transfers(x, y, tail)
        runs = self.intervals(y, tail)
        self.same(image(x.actions, wakes), image(runs, wakes_empty(not prev.x)))
        lives = self.groups.word(image(walk, lifetime))
        self.same(lives, image(runs, expected_life(not prev.x)))
        self.compare_masks(n, i, x, y, after)

    def prefix(self, n, data, ticks, exclude_return=True):
        try:
            if n not in self.local:
                self.local[n] = idle_edges.EdgesVerify(self.w, n)
            return self.read(n, data, ticks, exclude_return)
        except (_Wrong, idle_history._Wrong):
            return None

    def read(self, n, data, ticks, unique):
        w, image = self.w, self.maps.image
        counts = {}

        def take(key, size):
            if not size:
                return 0
            x = data.get(key, 0)
            require(w.size[x] >= size)
            counts[key] = size
            return w.slice(x, 0, size)

        if not ticks:
            return Frame(initial(n), {})
        sites, walks, fronts = [None]*n, {}, {}
        fronts[n+1], walks[n+1] = self.walks.scan(
            take((n+1, WALK), ticks), n-1, True, 0)
        both = 0
        for i in reversed(range(n)):
            visits = {k: image(walks[k], at_site(i)) for k in colors(i, n)}
            s, alone = self.site(n, i, take, visits, both, unique)
            sites[i] = s
            length = w.size[s.actions]+both
            require(0 <= alone <= length <= ticks)
            both = length-alone
            if i >= 2:
                fronts[i], walks[i] = self.walks.scan(
                    take((i, WALK), alone), i-2, False, i-2)
            elif i == 1:
                require(not alone)
            else:
                require(not both and alone == ticks and s.actions)

        last, flux, tails = -1, n, []
        for i, s in enumerate(sites):
            end = flux-s.flux
            require(0 <= end <= n and 0 <= s.flux <= n-i-1)
            fresh = not s.actions or w.at(s.actions, w.size[s.actions]-1)[0]
            if end:
                require(end > s.pending and (fresh or end-s.pending == 1))
                if i and not tails[-1].x:
                    require(i >= 2 and fronts[i] == last)
                last = i
            else:
                require(fresh and not s.span)
            tails.append(idle_history.Tail(end, s.pending, s.span-s.pending,
                                           int(bool(end and fresh))))
            flux = s.flux
        require(fronts[n+1] == last)

        after = n+1
        for i in reversed(range(n-1)):
            self.adjacent(n, i, sites[i], sites[i+1], tails[i], tails[i+1],
                          0 if tails[i+1].x else after, walks.get(i+1, 0))
            if tails[i+1].x:
                after = i+1
        return Frame(tuple(tails), counts)


class Thresholds(Discharges):
    verifier = Verify
    initial = staticmethod(initial)
    advance = staticmethod(advance)

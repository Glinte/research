"""Count inverse sweeps from 10 discharges and walks through gaps of zeros."""

from functools import cache
from typing import NamedTuple

from level_history import Check as Projections
from local_history import Predictor, Work, inverse
from local_history_words import Words


DROP, PAIR, WALK = range(3)


class Tail(NamedTuple):
    x: int
    gains: int = 0
    span: int = 0


class Drop(NamedTuple):
    x: int
    left: int
    color: int
    gains: int
    span: int


def motion(e):
    return 1 if e.x > 1 else -e.left


def start(n):
    return (Tail(n),) + (Tail(0),)*(n-1)


def step(tails):
    """Emit one record per positive site, plus the moving gap frontiers."""
    row = tuple(s.x for s in tails)
    after = inverse(row)
    samples = {}
    out = [Tail(y) for y in after]
    nearest = len(row)+1
    for i in reversed(range(len(row))):
        x, gains, span = tails[i]
        if not x:
            continue
        left = int(i > 0 and row[i-1] > 0)
        if nearest == i+1:
            samples[i, PAIR] = left
            out[i] = Tail(after[i], gains+1-left, span+1)
        else:
            e = Drop(x, left, nearest, gains, span)
            samples[i, DROP] = e
            samples[nearest, WALK] = motion(e)
        nearest = i
    return tuple(out), samples


class _Wrong(Exception):
    pass


def require(ok):
    if not ok:
        raise _Wrong


class Run(NamedTuple):
    """One positive interval, or a piece of it. None means no end yet."""
    first: int
    zeros: int
    ones: int
    end: int | None


def paste(a, b):
    if a is None:
        return b
    require(a.end is None)
    if a.first:
        require(b.first == 1)
    return Run(a.first, a.zeros+b.zeros, a.ones+b.ones, b.end)


class Segments(NamedTuple):
    head: Run
    body: int = 0
    tail: Run | None = None


class Groups:
    """Summarize intervals on a concatenation grammar by closing one seam."""

    def __init__(self, words):
        self.w = words
        self.cache = {}

    def combine(self, a, b):
        if a is None:
            return b
        if a.head.end is None:
            return b._replace(head=paste(a.head, b.head))
        piece = paste(a.tail, b.head)
        if piece.end is None:
            return a._replace(tail=piece)
        w = self.w
        body = w.join(w.join(a.body, w.letter(piece)), b.body)
        return Segments(a.head, body, b.tail)

    def scan(self, x):
        if not x:
            return None
        if x not in self.cache:
            w = self.w
            if w.children[x]:
                a, b = w.children[x]
                result = self.combine(self.scan(a), self.scan(b))
            else:
                result = Segments(w.value[x])
            self.cache[x] = result
        return self.cache[x]

    def word(self, x, finish=None):
        s = self.scan(x)
        if finish:
            s = self.combine(s, Segments(finish))
        if not s:
            return 0
        w = self.w
        if s.head.end is None:
            require(not finish)
            return w.letter(s.head._replace(end=0))
        out = w.join(w.letter(s.head), s.body)
        if s.tail:
            require(not finish)
            out = w.join(out, w.letter(s.tail._replace(end=0)))
        return out


class Walks:
    """Label steps by their departing site. A finite color resets after death."""

    def __init__(self, words):
        self.w = words
        self.cache = {}

    def scan(self, x, top, permanent, origin):
        if not x:
            return origin, 0
        key = x, top, permanent, origin
        if key not in self.cache:
            w = self.w
            if w.children[x]:
                a, b = w.children[x]
                mid, first = self.scan(a, top, permanent, origin)
                end, last = self.scan(b, top, permanent, mid)
                result = end, w.join(first, last)
            else:
                move = w.value[x]
                require(move in (-1, 0, 1))
                end = origin+move
                require(end >= 0)
                dead = end > top
                if dead:
                    require(not permanent)
                    end = top
                result = end, w.letter((origin, move, dead))
            self.cache[key] = result
        return self.cache[key]


def lifetime(tag):
    return Run(0, 1, 0, 1 if tag[2] else None)


@cache
def at_site(i):
    def get(tag):
        return tag[1] if tag[0] == i else None
    return get


@cache
def at_color(k):
    def get(e):
        return motion(e) if e.color == k else None
    return get


@cache
def segment(i):
    def emit(e):
        close = (e.color if e.x == 1 else i+1) if e.left else None
        return Run(e.x-e.gains, e.gains+1-e.left, e.span-e.gains+e.left, close)
    return emit


def bad_bit(bit):
    return 1 if bit not in (0, 1) else None


def one(bit):
    return 1 if bit else None


def bad_successor(a, b):
    if (a.x > 1) != bool(b.span) or (a.x == 1 and a.color != b.color):
        return 1
    return None


@cache
def invalid_drop(i, n):
    def check(e):
        if not (0 <= e.gains <= e.span < n-i and e.gains < e.x <= n):
            return 1
        if e.left not in (0, 1) or (not e.left and e.span != e.gains):
            return 1
        if i+2 <= e.color < n or e.color == n+1:
            return 1 if i+1 == n and e.x != 1 else None
        return 1
    return check


@cache
def packed_input(n):
    def test(e):
        return 1 if e.x == n else None
    return test


def transfer(e, next_drop):
    if e.x > 1:
        return ("transfer", e.x-1, e.left, next_drop.span, e.color)
    return None


@cache
def activation(left_ends_empty):
    def read(prior, run):
        waited = run.zeros > 0 or (not run.ones and left_ends_empty)
        return ("transfer", run.first, int(waited), run.ones, prior.end)
    return read


@cache
def expected_life(left_ends_empty):
    def read(run):
        if run.zeros:
            return Run(0, run.zeros, 0, int(run.ones > 0 or not left_ends_empty))
        return None
    return read


class Site(NamedTuple):
    drops: int
    left: int
    flux: int
    gains: int
    span: int


class Frame(NamedTuple):
    tails: tuple
    counts: dict


class Verify:
    """Check all three types of prefix, stopping at or before a return."""

    def __init__(self, words):
        self.w = words
        self.maps = Projections(words)
        self.groups = Groups(words)
        self.walks = Walks(words)
        self.sums = {0: (0, 0, 0)}

    def summary(self, x):
        """Left occupied count, sent mass and required 11 labels."""
        if x not in self.sums:
            w = self.w
            if w.children[x]:
                a, b = w.children[x]
                l, u, p = self.summary(a)
                r, v, q = self.summary(b)
                result = l+r, u+v, w.join(p, q)
            else:
                e = w.value[x]
                bits = w.build([0]*e.gains+[1]*(e.span-e.gains))
                result = e.left, e.x-1, bits
            self.sums[x] = result
        return self.sums[x]

    def site(self, n, i, drops, pairs):
        w, image = self.w, self.maps.image
        require(not image(drops, invalid_drop(i, n)))
        require(not image(drops, bad_successor, True))
        require(not image(pairs, bad_bit))
        if drops:
            first = w.at(drops, 0)
            require(first.color == n+1 and not first.span)
        left, sent, bits = self.summary(drops)
        k = w.size[bits]
        require(k <= w.size[pairs] and w.equal(bits, w.slice(pairs, 0, k)))
        span = w.size[pairs]-k
        require(span < n-i)
        gains = 0
        if span:
            require(drops and w.at(drops, w.size[drops]-1).x > 1)
            while gains < span and not w.at(pairs, k+gains):
                gains += 1
            require(all(w.at(pairs, k+j) for j in range(gains, span)))
        left += w.size[image(pairs, one)]
        return Site(drops, left, sent-w.size[pairs], gains, span)

    def positive(self, i, s, end):
        w = self.w
        finish = None
        if end:
            require(s.gains < end)
            finish = Run(end-s.gains, s.gains, s.span-s.gains, 0)
        else:
            require(not s.span)
            if s.drops:
                require(w.at(s.drops, w.size[s.drops]-1).left)
        return self.groups.word(self.maps.image(s.drops, segment(i)), finish)

    def adjacent(self, n, x, end, runs, color):
        w, image = self.w, self.maps.image
        left_ends_empty = end == 0
        marker = w.letter(Drop(0, 0, n+1, 0, x.span))
        give = image(w.join(x.drops, marker), transfer, True)
        init = w.letter(Run(0, 0, 0, n+1))
        take = image(w.join(init, runs), activation(left_ends_empty), True)
        require(w.equal(give, take))
        if x.drops:
            last = w.at(x.drops, w.size[x.drops]-1)
            if last.x == 1:
                wanted = w.at(runs, w.size[runs]-1).end if runs else n+1
                require(last.color == wanted)
        actual = self.groups.word(image(color, lifetime))
        require(w.equal(actual, image(runs, expected_life(left_ends_empty))))

    def prefix(self, n, data, ticks, exclude_return=True):
        try:
            return self.read(n, data, ticks, exclude_return)
        except _Wrong:
            return None

    def read(self, n, data, ticks, exclude_return):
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
            return Frame(start(n), {})
        sites, colors, fronts = [None]*n, {}, {}
        fronts[n+1], colors[n+1] = self.walks.scan(
            take((n+1, WALK), ticks), n-1, True, 0)
        both = 0
        for i in reversed(range(n)):
            visits = {k: image(word, at_site(i)) for k, word in colors.items() if k >= i+2}
            length = sum(w.size[x] for x in visits.values())
            require(length+both <= ticks)
            drops = take((i, DROP), length)
            for k, word in visits.items():
                require(w.equal(word, image(drops, at_color(k))))
            sites[i] = self.site(n, i, drops, take((i, PAIR), both))
            color = length+both-sites[i].left
            both = sites[i].left
            if i >= 2:
                fronts[i], colors[i] = self.walks.scan(
                    take((i, WALK), color), i-2, False, i-2)
            elif i == 1:
                require(not color)
            else:
                require(not both and color == ticks)

        require(sites[0].drops and w.at(sites[0].drops, 0).x == n)
        if exclude_return:
            require(w.size[image(sites[0].drops, packed_input(n))] == 1)
        tails = []
        last, flux = -1, n
        for i, s in enumerate(sites):
            end = flux-s.flux
            require(0 <= end <= n and 0 <= s.flux <= n-i-1)
            runs = self.positive(i, s, end)
            if i:
                self.adjacent(n, sites[i-1], tails[-1].x, runs, colors.get(i, 0))
                if end and not tails[-1].x:
                    require(i >= 2 and fronts[i] == last)
            else:
                require(end and w.size[runs] == 1 and w.at(runs, 0).first == n)
            tails.append(Tail(end, s.gains, s.span))
            flux = s.flux
            if end:
                last = i
        require(fronts[n+1] == last)
        return Frame(tuple(tails), counts)


class Discharges:
    """Discover the histories from the initial row with no zero-run clocks."""

    verifier = Verify
    initial = staticmethod(start)
    advance = staticmethod(step)

    def __init__(self):
        self.reset()

    def reset(self):
        self.words = Words()
        self.verify = self.verifier(self.words)
        self.work = Work()
        self.histories = {}

    def propose(self, tails, first, initial):
        w, histories = self.words, self.histories
        n = len(tails)
        trials = {key: c for key, h in histories.items() if (c := h.propose())}
        if any(key not in trials or w.at(histories[key].data, trials[key].start) != c
               for key, c in initial.items()):
            return None
        past = {key: h.data for key, h in histories.items()}
        offers = past.copy()
        for key, c in trials.items():
            source = w.slice(past[key], c.start, c.start+c.length)
            offers[key] = w.join(past[key], source)
        low, high = 1, trials[n+1, WALK].length
        best, additional = first, dict.fromkeys(initial, 1)
        while low < high:
            mid = (low+high+1)//2
            frame = self.verify.prefix(n, offers, self.work.copied+self.work.literals+mid)
            if frame is None:
                high = mid-1
            else:
                best, low = frame.tails, mid
                additional = {k: count-w.size[past.get(k, 0)] for k, count in frame.counts.items()
                              if count > w.size[past.get(k, 0)]}
        exhausted = False
        for key, k in additional.items():
            c = trials[key]
            histories[key].copy(c.start, k)
            exhausted |= k == c.length
        self.work.copied += low
        self.work.longest = max(self.work.longest, low)
        return best, exhausted

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.reset()
        tails = self.initial(n)
        while True:
            after, records = self.advance(tails)
            self.work.rounds += 1
            result = self.propose(tails, after, records)
            if result is not None:
                tails, exhausted = result
                if tails[0].x == n:
                    break
                if exhausted:
                    continue
                after, records = self.advance(tails)
                self.work.conflicts += 1
            for key, c in records.items():
                if key not in self.histories:
                    self.histories[key] = Predictor(self.words)
                self.histories[key].put(c)
            tails = after
            self.work.literals += 1
            if tails[0].x == n:
                break

        period = self.work.copied + self.work.literals
        visits = self.words.size[self.histories[n-1, DROP].data]
        epsilon = visits % 2 if n > 1 else 0
        return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-n+1)

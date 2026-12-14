"""Count inverse sweeps from 10 discharges and walks through gaps of zeros."""

from functools import cache
from typing import NamedTuple

from local_history import inverse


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

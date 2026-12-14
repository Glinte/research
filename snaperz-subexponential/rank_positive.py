"""Count even widths with two separate descriptions of each occupied run."""

from functools import cache
from typing import NamedTuple

from additive_history import match
from idle_history import Frame, Idle, _check, _Wrong
from level_history import Check
from local_history import inverse


class Site(NamedTuple):
    x: int
    # Zero for an unselected or not yet started run. On a continuing
    # selected run use 1 before its first discharge and 2 afterwards.
    mode: int = 0


def step(tails):
    row = tuple(t.x for t in tails)
    out = inverse(row)
    states, records = [], {}
    for i, t in enumerate(tails):
        s, nxt = int(row[i] > 0), int(out[i] > 0)
        a = int(i > 0 and s and row[i-1] > 0)
        u = int(i+1 < len(row) and row[i+1] > 0)
        v = int(i+1 < len(row) and out[i+1] > 0)
        mode = getattr(t, 'mode', 0)
        p = int(s and (mode != 0 or not a))
        records[i, 0] = (s, nxt, a, p, (1-p)*u, (1-p)*v)
        records[i, 1] = (p, p*a, p*u, p*v)
        if not u and v:
            records[i+1, 2] = (out[i+1], p, int(i > 0 and p and mode != 2))
        following = (2 if mode == 2 or not u else 1) if p and nxt else 0
        states.append(Site(out[i], following if i else 0))
    return tuple(states), records


class Outer(NamedTuple):
    s: int
    nxt: int
    hit: int
    born: int
    selected: int
    selected_hit: int
    selected_end: int
    u: int
    v: int
    c: int
    rise: int
    starts: int
    plain_gives: int
    singleton: int
    waiting: int


class Inner(NamedTuple):
    selected: int
    selected_hit: int
    selected_end: int
    u: int
    v: int
    c: int
    rise: int
    first: int
    gains: int
    later: int


class Values(NamedTuple):
    sender: int
    first: int
    plain: int
    initial: int
    later: int
    receiver: int
    plain_gives: int
    plain_sent: int
    base: int


class _OuterState(NamedTuple):
    s: int
    ongoing: int = 0
    selected: int = 0
    hit: int = 0
    parity: int = 0


class _InnerState(NamedTuple):
    mode: int = 0
    gains: int = 0


def _scan(w, columns):
    """Apply a finite scan with a fixed set of optionally filtered outputs."""
    def decorate(transition):
        @cache
        def visit(node, state=None):
            if not node:
                return state, columns(*([0]*len(columns._fields)))
            if not w.children[node]:
                state, values = transition(w.value[node], state)
                return state, columns(*(0 if c is None else w.letter(c) for c in values))
            a, b = w.children[node]
            middle, left = visit(a, state)
            end, right = visit(b, middle)
            return end, columns(*(w.join(x, y) for x, y in zip(left, right, strict=True)))
        return visit
    return decorate


class Verify(Check):
    rises_only = False

    def __init__(self, words, n):
        if n < 2 or n % 2:
            raise ValueError('positive even width required')
        super().__init__(words)
        self.n = n

        @_scan(words, Outer)
        def outer(letter, state):
            if self.rises_only:
                s, nxt, a, p, v = letter
                u = int(s and not p and nxt)
                _check(not (u and v))
            else:
                s, nxt, a, p, u, v = letter
            _check(all(x in (0, 1) for x in letter))
            _check(state.s == s and a <= s)
            if state.ongoing:
                _check(p == state.selected and a >= state.hit)
            else:
                _check(p == s-a)
            _check(not p or (not u and not v))
            if not s:
                _check(u == v)
            elif not p:
                _check(a and nxt == u)
            start = s and not state.ongoing
            after = _OuterState(nxt, s*nxt, p, a, state.parity ^ s)
            return after, Outer(s, nxt, a, (1-s)*nxt, p, p*a, p*(1-nxt),
                                u, v, s*u, (1-u)*v, p if start else None,
                                v if s and not p and not nxt else None,
                                s*(1-state.ongoing)*(1-nxt), s-a)

        @_scan(words, Inner)
        def inner(letter, state):
            p, a, u, v = letter
            _check(all(x in (0, 1) for x in letter))
            if self.rises_only:
                _check(not (u and v))
            _check(p or not (a or u or v or state.mode))
            mode, g = state
            first = gains = later = None
            drop = p*a*(1-u)
            if p:
                if u:
                    g += 1-a
                    _check(g < n)
                    mode = mode or 1
                else:
                    if mode != 2:
                        # Every selected birth has base at least two.
                        _check(v)
                        gains = g
                    else:
                        _check(v == (g > 0))
                        if v:
                            later = g
                    if v:
                        first = int(mode != 2)
                    mode = 0 if drop else 2
                    g = 0
            return _InnerState(mode, g), Inner(p, a, drop, u, v, u, (1-u)*v,
                                                first, gains, later)

        @_scan(words, Values)
        def values(letter, state):
            h, p, first = letter
            _check(1 <= h < n and p in (0, 1) and first in (0, 1) and first <= p)
            r = 1-h % 2
            return state, Values(p, first if p else None, h if not p else None,
                                 h if first else None, h if p and not first else None,
                                 r, int(h > 1) if not r else None,
                                 h-1 if not r and h > 1 else None, h-1 if r else None)

        self.outer, self.inner, self.values = outer, inner, values

        @cache
        def head(word, x, unique):
            # A head stays positive, gaining on every right hit and
            # resetting to one otherwise. Check the first return separately.
            if not word:
                return x
            if words.children[word]:
                a, b = words.children[word]
                return head(b, head(a, x, unique), unique)
            _check(x < n or not unique)
            y = x+1 if words.value[word] else 1
            _check(y <= n)
            return y

        self.head = head
        # Grammar nodes are immutable. Repeated probes often compare exactly
        # the same projected words at an unchanged site.
        self.add = cache(self.add)

    def add(self, a, b, c):
        w = self.w
        _check(w.size[a] == w.size[b] == w.size[c])
        result = match(w, a, b, c)
        _check(result.length == w.size[c])
        return result.triples

    def same(self, a, b):
        _check(self.w.equal(a, b))

    def supports(self, site, x, y, right, zeros):
        s, nxt = (right.s, right.nxt) if right else (zeros, zeros)
        self.add(x.u, y.u, s)
        self.add(x.v, y.v, nxt)

    def prefix(self, data, ticks, *, unique=True):
        """Check X,Y tick tapes and consume H exactly at receiver births."""
        if type(ticks) is not int or ticks < 0:
            raise ValueError('nonnegative number of ticks required')
        n, w = self.n, self.w
        counts = {}
        if not ticks:
            return Frame((Site(n),)+(Site(0),)*(n-1),
                         {(i, k): 0 for i in range(n) for k in range(3)}, 0)

        def take(i, k, length):
            counts[i, k] = length
            word = data.get((i, k), 0)
            _check(w.size[word] >= length)
            return w.slice(word, 0, length)

        try:
            zeros = self._constant(0, ticks)
            ones = self._constant(1, ticks)
            outputs, tails = [], []
            for i in range(n):
                end, x = self.outer(take(i, 0, ticks), _OuterState(int(i == 0)))
                initial = _InnerState() if i else _InnerState(2, n-1)
                end_y, y = self.inner(take(i, 1, ticks), initial)
                self.same(x.selected, y.selected)
                self.same(x.selected_hit, y.selected_hit)
                self.same(x.selected_end, y.selected_end)
                h = take(i, 2, w.size[self.image(x.born, _positive)])
                incoming = self.values(h)[1]
                if not i:
                    self.same(x.hit, zeros)
                    self.same(x.selected, ones)
                    self.same(x.nxt, ones)
                    _check(not w.at(y.u, 0))
                    pile = self.head(w.slice(y.u, 1, ticks), 1, unique)
                    base = 0
                    plain_gives = plain_sent = 0
                else:
                    # At most one birth has not yet reached its first tick.
                    started = w.size[x.starts]
                    _check(w.size[h] == started+int(end.s and not end.ongoing))
                    self.same(x.starts, w.slice(incoming.receiver, 0, started))
                    # Omit an unfinished ordinary run or a selected one
                    # that has yet to discharge. A new endpoint has no mode.
                    pile = 0
                    paid = w.size[h]
                    if end.s:
                        _check(paid)
                        if end_y.mode != 2:
                            paid -= 1
                            pile = w.at(h, paid)[0]
                        else:
                            pile = 1
                        pile += end_y.gains
                        _check(pile <= n)
                    done = self.values(w.slice(h, 0, paid))[1]
                    base = done.base
                    plain_gives, plain_sent = done.plain_gives, done.plain_sent
                tails.append(Site(pile, end_y.mode if i else 0))
                self.same(x.plain_gives, plain_gives)
                outputs.append((x, y, incoming, base, plain_sent))

            empty = self.values(0)[1]
            for i, (x, y, _, base, plain) in enumerate(outputs):
                if i+1 == n:
                    right = None
                    c = born = zeros
                    cargo = empty
                else:
                    right, _, cargo, _, _ = outputs[i+1]
                    c, born = right.hit, right.born
                self.supports(i, x, y, right, zeros)
                self.add(x.c, y.c, c)
                tagged = self.add(x.rise, y.rise, born)
                self.same(self.image(tagged, _sender), cargo.sender)
                self.same(y.first, cargo.first)
                self.same(plain, cargo.plain)
                self.same(y.later, cargo.later)
                self.add(base, y.gains, cargo.initial)
            return Frame(tuple(tails), counts, end.parity)
        except _Wrong:
            return None

    def _constant(self, bit, length):
        w, out, z = self.w, 0, self.w.letter(bit)
        while length:
            if length & 1:
                out = w.join(out, z)
            z = w.join(z, z)
            length >>= 1
        return out


def _positive(bit):
    return bit if bit else None


def _sender(triple):
    return triple[1] if triple[2] else None


class Positive(Idle):
    verifier = Verify
    advance = staticmethod(step)

    @staticmethod
    def horizon(words, data, time, base):
        return min(words.size[word] for (_, k), word in data.items() if k != 2)

    def probe(self, data, ticks, time, tails, parity):
        if ticks-time > len(tails):
            return self.verify.prefix(data, ticks)
        # The two tick tapes determine every H position. A short trial can
        # therefore be compared literally from the last verified endpoint.
        w = self.words
        counts = {key: w.size[history.data] for key, history in self.histories.items()}
        for t in range(time, ticks):
            if t and tails[0].x == len(tails):
                return None
            parity ^= tails[-1].x
            tails, symbols = self.advance(tails)
            for key, value in symbols.items():
                i = counts[key]
                if i == w.size[data[key]] or w.at(data[key], i) != value:
                    return None
                counts[key] += 1
        return Frame(tails, counts, parity)

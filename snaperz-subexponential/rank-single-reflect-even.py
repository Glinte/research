"""Count even widths using separate words for first and last discharges."""

from functools import cache
from typing import NamedTuple

from additive_history import match
from idle_edges import Edges, EdgesVerify
from idle_history import Frame, Tail, _check, _Wrong, step


class Progress(NamedTuple):
    x: int
    gains: int = 0
    idle: int = 0
    fresh: int = 0
    paid: int = 0


def emit(tails):
    following, events = step(tuple(Tail(*t[:4]) for t in tails))
    updated, out = [], {}
    for i, t in enumerate(tails):
        paid = getattr(t, 'paid', 0)
        e = events.get((i, 0))
        if e is not None and not (e.occupied and e.right):
            out[i, 0] = e
            if e.occupied:
                l, c, d = events[i, 1]
                f, gap, q = t.fresh, c+d-1, t.x-1
                if gap:
                    out[i, 2] = (l, gap, f)
                if q:
                    out[i, 4] = (l, q, f)
                if f:
                    out[i, 5] = (c if l else 0, t.x-c, 1-l)
                if l:
                    out[i, 3] = (paid+c, d, 1-f)
                    if not f:
                        out[i, 6] = c
                    paid = 0
                else:
                    out[i, 1] = (f, c)
                    if i:
                        paid += c+1
        updated.append(Progress(*following[i], paid))
    return tuple(updated), out


class SplitVerify(EdgesVerify):
    def __init__(self, words, n):
        if n % 2:
            raise ValueError('even width required')
        super().__init__(words, n)
        w, letter = words, words.letter

        @cache
        def census(a, fresh):
            if not a:
                return fresh, (0,)*7
            if w.children[a]:
                l, r = w.children[a]
                mid, u = census(l, fresh)
                end, v = census(r, mid)
                return end, tuple(x+y for x, y in zip(u, v))
            s, y, _, p, give = w.value[a]
            drop = int(s and not y)
            return int(not s), (1, s*y, int(bool(p)), drop, int(bool(give)),
                                s*fresh, drop*(1-fresh))

        def lift(outputs):
            def wrap(rule):
                @cache
                def run(word, state=None):
                    if not word:
                        return state, (0,)*outputs
                    if not w.children[word]:
                        return rule(w.value[word], state)
                    a, b = w.children[word]
                    mid, u = run(a, state)
                    end, v = run(b, mid)
                    return end, tuple(w.join(x, y) for x, y in zip(u, v))
                return run
            return wrap

        @lift(7)
        def events(e, state):
            f, initial = state
            s, y, _, p, give = e
            if not s:
                return (1, False), (0,)*7
            l = 1-y
            # The positive lists carry *both* flags in each direction.
            label = letter((l, f))
            return (0, False), (label if p else 0, label if give else 0,
                                letter(f) if not l else 0, letter(1-f) if l else 0,
                                letter(1-l) if f else 0,
                                letter(0 if initial else give) if not f and not l else 0,
                                letter(give) if not f and l else 0)

        @lift(7)
        def internal(entry, state):
            f, c = entry
            _check(f in (0, 1) and 0 <= c < n)
            amounts = letter(c) if c else 0
            return state, (letter(f), letter(int(c > 0)),
                           letter(int(c > 0)) if not f else 0,
                           amounts if not f else 0, letter(c) if f else 0,
                           w.join(letter(0) if f else 0, letter(c+1)),
                           amounts if f else 0)

        @lift(3)
        def final(c, state):
            _check(0 <= c < n)
            return state, (letter(c), letter(int(c > 0)), letter(c) if c else 0)

        @lift(7)
        def runs(record, state):
            l, amount, f = record
            _check(l in (0, 1) and f in (0, 1) and 0 < amount < n)
            result = [letter((l, f)), letter(amount), letter(1) if amount == n-1 else 0]
            result += [letter(amount) if i == 2*l+f else 0 for i in range(4)]
            return state, tuple(result)

        @lift(8)
        def episode(record, mass):
            a, b, many = record
            _check(a >= 0 and 1 <= b <= n and many in (0, 1))
            if many:
                _check(b > 1 and (not mass or a == 0))
            else:
                _check(a+b <= n)
            value = a+b-1
            return mass, (letter(a), letter(b), letter(many), letter(int(value > 0)),
                          letter(b-1) if many else 0, letter(a) if many else 0,
                          letter(value) if not many and value else 0,
                          letter(a) if not many else 0)

        @cache
        def sums(word):
            if not word:
                return None, 0, 0
            if not w.children[word]:
                v = w.value[word]
                return (None, 0, v) if v else (0, 0, 0)
            a, b = w.children[word]
            l, p, x = sums(a)
            r, q, y = sums(b)
            if r is None:
                return l, p, x+y
            if l is None:
                return x+r, q, y
            return l, w.join(w.join(p, letter(x+r)), q), y

        self.census, self.events = census, events
        self.internal, self.final = internal, final
        self.runs, self.episode, self.sums = runs, episode, sums

    def prefix(self, data, ticks, *, unique=True):
        w, n = self.w, self.n
        if type(ticks) is not int or ticks < 0:
            raise ValueError('bad prefix length')
        counts, tails = {}, []
        low = high = delays = passed = 0

        def same(a, b):
            _check(w.equal(a, b))

        def add(a, b, c):
            _check(w.size[a] == w.size[b] == w.size[c])
            _check(match(w, a, b, c).length == w.size[a])

        def trim(a):
            _check(a)
            return w.slice(a, 0, w.size[a]-1)

        try:
            for i in range(n):
                head, last = i == 0, i == n-1
                tapes = self.select([data.get((i, j), 0) for j in range(7)],
                                    ticks, int(not head))
                for j, v in enumerate(tapes):
                    counts[i, j] = w.size[v]
                a, x, kt, dt, km, hm, y = tapes
                if head and ticks:
                    _check(a and w.at(a, 0) == (1, 1, 0, 0, 1))
                state = head, last, int(head), 0, int(not head), 0
                (_, _, s, drop, empty, right), e = self.edge(a, state)
                left, zeros, gains, births = e[:4]
                _, flags = self.events(a, (int(not head), head))
                _, (xf, xp, xq, x00, first, groups, x01) = self.internal(x)
                _, (ys, yp, y10) = self.final(y)
                _, (lt, sent, _, t00, t01, t10, t11) = self.runs(kt)
                _, (lm, given, roots, m00, m01, m10, m11) = self.runs(km)
                _, (span, d, di, dp, db, da, sole_t, a_t) = self.episode(dt, False)
                _, (_, h, hi, hp, hb, _, sole_m, a_m) = self.episode(hm, True)
                tl, ml, f, fi, li, q00, q10 = flags
                for expected, actual in ((tl, lt), (ml, lm), (f, xf), (fi, di),
                                         (li, hi), (q00, xq), (q10, yp)):
                    same(expected, actual)

                # Projection indices are (drop, fresh). Empty amounts are
                # checked by their event bits before using positive lists.
                same(e[6], xp)
                same(e[5], dp)
                same(e[8], hp)
                same(t00, x00)
                same(t01, x01)
                same(a_t, a_m)
                same(m00, w.join(w.letter(n-1), x00) if head and ticks else x00)
                _check(w.size[y] == w.size[db])
                same(m10, y10)
                same(t11, sole_t)
                same(m11, sole_m)
                add(ys, db, t10)
                add(first, hb, m01)

                trailing = ticks-w.size[a]-self.duration(kt)
                _check(not trailing or (s and right and not last and trailing < n))
                fresh = int(s and empty)
                base = n if head and not ticks else 1
                paid = 0
                if head:
                    c = trailing
                    if unique:
                        _check(w.size[roots] == int(ticks > 0))
                else:
                    # On the nonfinal list each fresh flag starts a group.
                    # Its sum, plus the final gain, is the full initial span.
                    pre, partial, rest = self.sums(groups)
                    _check(not pre)
                    if s and not fresh:
                        paid = rest
                    elif rest:
                        partial = w.join(partial, w.letter(rest))
                    add(partial, ys, da)

                    same(low, births)
                    pre, complete, end = self.sums(high)
                    if pre is not None:
                        complete = w.join(w.letter(pre), complete)
                    if drop:
                        complete = w.join(complete, w.letter(end))
                        end = 0
                    same(complete, span)
                    c = end-paid
                    _check(0 <= c <= trailing)
                    same(delays, trim(d) if drop else d)
                    if fresh:
                        _check(passed)
                        base = w.at(passed, w.size[passed]-1)
                        passed = trim(passed)
                    same(passed, h)
                tails.append(Progress(base+c if s else 0, c, trailing-c, fresh, paid))
                low, high, delays, passed = zeros, gains, sent, given
            return Frame(tuple(tails), counts, w.size[left] & 1)
        except _Wrong:
            return None


class SplitEdges(Edges):
    tapes = 7
    verifier = SplitVerify
    advance = staticmethod(emit)

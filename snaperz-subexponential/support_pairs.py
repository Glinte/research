"""Count by adjacent supports and a marked length per positive run.

The mark says whether the run had more than one discharge. See
support-mirror.md for the two directions of time and the additive test.
"""

from functools import cache
from typing import NamedTuple

from additive_history import match
from crossing_duality import retiming_word
from idle_history import Frame, Idle, _check, _Wrong
from local_history import inverse
from snaperz import sweep


class RunTail(NamedTuple):
    x: int
    overlap: int
    seen: int


def pairs(x):
    s = tuple(int(a > 0) for a in x) + (0,)
    return tuple(zip(s, s[1:]))


def step(tails):
    x = tuple(t.x for t in tails)
    y = inverse(x)
    records, out = {}, []
    for i, ((s, u), (a, b), v) in enumerate(zip(pairs(x), pairs(y), pairs(retiming_word(x)))):
        records[i, 0] = s, u, a, b
        records[i, 1] = v
        # Idle supplies zero counters at time zero.
        overlap, seen = tails[i][1:3]
        overlap += int(i > 0 and x[i-1] > 0 and s)
        if s and not a:
            records[i, 2] = overlap, seen
        out.append(RunTail(y[i], overlap if a else 0, int(a and (seen or (s and not u)))))
    return tuple(out), records


class PairVerify:
    marked_runs = True

    def __init__(self, words, n):
        self.n = n
        self.w = w = words
        x = (n,) + (0,)*(n-1)
        ramp = []
        for _ in range(n-1):
            ramp.append(pairs(x))
            x = sweep(x)
        self.ramp = [w.build(col) for col in zip(*ramp)] if ramp else [0]
        letter = w.letter

        @cache
        def scan(word, rule, state):
            if not w.children[word]:
                return rule(w.value[word], state)
            a, b = w.children[word]
            mid, u = scan(a, rule, state)
            end, v = scan(b, rule, mid)
            return end, tuple(w.join(i, j) for i, j in zip(u, v))

        def normal(record, state):
            head, last, expected, gamma, first = state
            s, u, a, b = record
            _check(all(t in (0, 1) for t in record) and expected == (s, u))
            _check(not head or a)
            _check(not last or not b)
            _check(s or u == b)
            _check(not (s and u) or a)
            event = middle = multi = flag = overlap = roots = 0
            if s and u:
                gamma += 1
                _check(gamma < n)
                if not b:
                    overlap = letter(gamma)
            else:
                event = letter((s, u, int(s and b)))
                if s:
                    if head and gamma == n-1:
                        roots = letter(1)
                    if not a:
                        flag = letter(int(first >= 0))
                        if first >= 0:
                            multi = letter(gamma if self.marked_runs else -gamma)
                        elif not self.marked_runs:
                            multi = letter(0)
                        first = -1
                    elif first < 0:
                        first = gamma
                    else:
                        middle = letter(gamma)
                gamma = 0
            return ((head, last, (a, b), gamma, first),
                    (letter(s), letter(u), event, middle, multi, flag, overlap, roots))

        def finish(state, next_active):
            q, first = state
            event = middle = multi = given = 0
            if q >= 0:
                event = letter((1, 0, int(q > 0)))
                if q:
                    given = letter(q)
                if first < 0:
                    first = q
                    if not next_active and not self.marked_runs:
                        multi = letter(0)
                elif next_active:
                    middle = letter(q)
                else:
                    multi = letter(q)
            return (-1, first if next_active else -1), (event, middle, multi, given)

        def mirror(record, state):
            s, u = record
            q, first = state
            if s and u:
                _check(0 <= q < n-1)
                return (q+1, first), (0, 0, 0, 0)
            (_, first), (e, m, f, g) = finish(state, s)
            if not s:
                e = w.join(e, letter((0, u, 0)))
            return (0 if s else -1, first), (e, m, f, g)

        def supports(record, state):
            s, u = record
            _check(s in (0, 1) and u in (0, 1))
            return None, (letter(s), letter(u))

        def marker(record, state):
            b, flag = record
            _check(1 <= b <= n and flag in (0, 1))
            return None, (letter(b), letter(flag), letter(b-1) if flag else 0)

        @cache
        def kept(word):
            if w.children[word]:
                return sum(kept(a) for a in w.children[word])
            return int(w.value[word] != (1, 1))

        @cache
        def ones(word):
            if w.children[word]:
                return sum(ones(a) for a in w.children[word])
            return w.value[word]

        @cache
        def relation(a, b, c):
            length = w.size[a]
            if w.size[b] != length or w.size[c] != length:
                return False
            if length <= n*n:
                return all(w.at(a, i)+w.at(b, i) == w.at(c, i) for i in range(length))
            return match(w, a, b, c).length == length

        self.relation = relation
        self.ones = ones
        self.kept = kept
        self.scan, self.normal, self.mirror = scan, normal, mirror
        self.finish, self.supports, self.marker = finish, supports, marker

    def consumed(self, word, count):
        w, used = self.w, 0
        _check(self.kept(word) >= count)
        while w.children[word]:
            a, b = w.children[word]
            if count < self.kept(a):
                word = a
            else:
                word, count, used = b, count-self.kept(a), used+w.size[a]
        return used + int(count > 0 or not self.kept(word))

    def check_runs(self, get, site, left, right, overlap, flags, final, multi):
        marked = get(site, 2, self.w.size[flags])
        if marked:
            _, (sizes, labels, excess) = self.scan(marked, self.marker, None)
        else:
            sizes = labels = excess = 0
        _check(self.w.equal(sizes, overlap))
        _check(self.w.equal(labels, flags))
        _check(self.relation(final, excess, multi))

    def prefix(self, data, ticks, *, unique=True):
        """Check both support histories and only the completed run records."""
        n, w = self.n, self.w
        counts, tails = {}, []
        if not ticks:
            return Frame((RunTail(n, 0, 0),)+(RunTail(0, 0, 0),)*(n-1),
                         {(i, j): 0 for i in range(n) for j in range(2+self.marked_runs)}, 0)

        def get(i, j, length):
            counts[i, j] = length
            word = data.get((i, j), 0)
            _check(length <= w.size[word])
            return w.slice(word, 0, length)

        def equal(a, b):
            _check(w.equal(a, b))

        try:
            previous = n+ticks
            overlap = trailing = passed = left = 0
            for i in range(n):
                a, b = get(i, 0, ticks), get(i, 1, ticks)
                state = not i, i == n-1, (int(not i), 0), 0, -1
                (_, _, (s, u), gamma, first), output = self.scan(a, self.normal, state)
                own, right, events, middle, multi, flags, lengths, roots = output
                if unique:
                    _check(w.size[roots] == (ticks if n == 1 else 0))
                    _check(n > 1 or ticks == 1)

                z = w.join(self.ramp[i], b)
                _, (v, r) = self.scan(z, self.supports, None)
                if i:
                    equal(last_right, own)
                    equal(last_r, v)
                    _check(last_u == s)
                if i == n-1:
                    _check(not u and not self.ones(r))
                last_right, last_r, last_u = right, r, u

                end = self.consumed(z, w.size[events])
                _check(int(previous > end) == s and end <= previous)
                x = previous-end
                previous = end
                section = w.slice(z, 0, end)
                _check(section)
                state, parts = self.scan(section, self.mirror, (-1, -1))
                (_, first_q), extra = self.finish(state, s)
                emitted, inside, final, given = (w.join(p, q) for p, q in zip(parts, extra))
                equal(events, emitted)
                equal(middle, inside)

                self.check_runs(get, i, left, a, overlap, flags, final, multi)
                left = a

                if s and first >= 0:
                    if i:
                        _check(passed)
                        incoming = w.at(passed, w.size[passed]-1)
                    else:
                        incoming = n
                    _check(first_q == first+incoming-1 and gamma >= trailing)
                tails.append(RunTail(x, trailing if s else 0, int(first >= 0)))
                overlap, trailing, passed = lengths, gamma, given
            _check(previous == ticks)
            dual = retiming_word(tuple(t.x for t in tails))
            for t in range(ticks-1, max(-1, ticks-n), -1):
                dual = inverse(dual)
                _check(pairs(dual) == tuple(w.at(data[i, 1], t) for i in range(n)))
            return Frame(tuple(tails), counts, self.ones(own) & 1)
        except _Wrong:
            return None


class Pairs(Idle):
    verifier = PairVerify
    advance = staticmethod(step)

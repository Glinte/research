"""Count with positive gains on a separate clock. See rank-single-reflect.md."""

from functools import cache
from typing import NamedTuple

from additive_history import match
from idle_edges import Edges, EdgesVerify, advance
from idle_history import Frame, Tail, _check, _Wrong


class Progress(NamedTuple):
    x: int
    gains: int
    idle: int
    fresh: int
    paid: int = 0


def emit(tails):
    """Emit one gain record only when c>0. The final tape counts closed runs."""
    following, records = advance(tuple(Tail(*t[:4]) for t in tails))
    updated = []
    for i, t in enumerate(tails):
        paid = getattr(t, 'paid', 0)
        if (i, 0) in records:
            left, c = records.pop((i, 1), (0, 0))
            records[i, 0] = (records[i, 0], int(c > 0))
            if c:
                records[i, 1] = (left, t.fresh, int(i > 0 and not paid), c)
                if i:
                    paid += c
            if left:
                records[i, 6] = paid
                paid = 0
        updated.append(Progress(*following[i], paid))
    return tuple(updated), records


class PositiveVerify(EdgesVerify):
    def __init__(self, words, n):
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
            (s, y, _, p, give), positive = w.value[a]
            return int(not s), (1, int(bool(positive)), int(bool(p)), int(s and not y),
                                int(bool(give)), int(bool(s and fresh)), int(s and not y))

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

        @lift(6)
        def events(entry, state):
            e, positive = entry
            head, initial, fresh, pending = state
            s, y, _, gap, give = e
            _check(positive in (0, 1) and (s or not positive))
            l = int(s and not y)
            if s and not l:
                _check(gap == positive)
            if s and not fresh:
                _check(give == (int(n > 1) if initial else positive))
            labels = (l, fresh, int(not head and not pending))
            pending = int(not head and (pending or positive))
            out = (letter(e), letter(labels) if positive else 0,
                   letter(positive) if l else 0,
                   letter(positive) if s and fresh else 0,
                   letter(pending) if l else 0, letter(1-l) if s else 0)
            return (head, False, int(not s), 0 if l else pending), out

        @lift(6)
        def gains(entry, state):
            l, fresh, start, c = entry
            _check(0 < c < n)
            out = [letter((l, fresh, start)), w.join(letter(0), letter(c)) if start else letter(c)]
            for flag in (l, fresh):
                out.extend((letter(c) if flag else 0, letter(c) if not flag else 0))
            return state, tuple(out)

        @lift(2)
        def positive(c, state):
            _check(type(c) is int and c >= 0)
            return state, (letter(int(c > 0)), letter(c) if c else 0)

        @cache
        def sums(word):
            # Sum positive letters between zeros. Keep both boundary
            # fragments as integers and all interior sums as a grammar.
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

        def groups(word):
            pre, mid, suf = sums(word)
            return (0 if pre is None else w.join(letter(pre), mid)), suf

        self.census = census
        self.events, self.gains = events, gains
        self.positive, self.groups = positive, groups

    def prefix(self, data, ticks, *, unique=True):
        w, n = self.w, self.n
        if type(ticks) is not int or ticks < 0:
            raise ValueError('bad prefix length')
        counts, tails = {}, []
        low = high = delays = passed = 0

        def same(a, b):
            _check(w.equal(a, b))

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
                state = head, head, int(not head), 0
                (_, _, _, pending), extra = self.events(tapes[0], state)
                a, labels, flagged_time, flagged_mass, active, steps = extra
                if head and ticks:
                    _check(a and w.at(a, 0) == (1, 1, 0, 0, int(n > 1)))
                state = head, last, int(head), 0, int(not head), 0
                (_, _, s, drop, empty, right), e = self.edge(a, state)
                left, zeros, gains, births = e[:4]
                _, g = self.gains(tapes[1])
                same(labels, g[0])
                outgoing, incoming = [], []
                for j, announced in enumerate((flagged_time, flagged_mass)):
                    _, k = self.runs(tapes[2*j+2], None)
                    _, m = self.marked(tapes[2*j+3], None)
                    flag, on, _ = e[4+3*j:7+3*j]
                    flagged, plain = g[2+2*j:4+2*j]
                    marked, marked_out, plain_out, sent, roots = k
                    inc, status, nonzero, received = m
                    same(flag, marked)
                    same(on, status)
                    _, (present, amounts) = self.positive(inc)
                    same(announced, present)
                    same(flagged, amounts)
                    if head and j == 1 and ticks and n > 1:
                        plain = w.join(w.letter(n-1), plain)
                    same(plain, plain_out)
                    same(nonzero, marked_out)
                    outgoing.append(sent)
                    incoming.append(received)
                    if head and j == 1 and unique:
                        if n == 1:
                            _check(ticks <= 1)
                        else:
                            _check(w.size[roots] == int(ticks > 0))

                trailing = ticks-w.size[a]-self.duration(tapes[2])
                _check(not trailing or (s and right and not last and trailing < n))
                fresh = int(s and empty)
                base = n if head and not ticks else 1
                paid = 0
                if head:
                    c = trailing
                else:
                    # Each group with a positive gain starts with a zero
                    # separator. Only the last group can still be open.
                    completed, tail = self.groups(g[1])
                    if completed:
                        completed = w.slice(completed, 1, w.size[completed])
                    if pending:
                        paid = tail
                    elif tail:
                        completed = w.join(completed, w.letter(tail))
                    _, (nonempty, sums) = self.positive(tapes[6])
                    same(active, nonempty)
                    same(completed, sums)

                    same(low, births)
                    # Between consecutive drops the left edge emits
                    # one per gain and one per nonterminal discharge.
                    moves, rest = self.groups(steps)
                    high_counts, end = self.groups(high)
                    if drop:
                        high_counts = w.join(high_counts, w.letter(end))
                        end = 0
                    size = w.size[moves]
                    _check(size == w.size[tapes[6]] == w.size[high_counts])
                    _check(match(w, moves, tapes[6], high_counts).length == size)
                    c = end-rest-paid
                    _check(0 <= c <= trailing)
                    same(delays, trim(incoming[0]) if drop else incoming[0])
                    if fresh:
                        _check(passed)
                        base = w.at(passed, w.size[passed]-1)
                        passed = trim(passed)
                    same(passed, incoming[1])
                tails.append(Progress(base+c if s else 0, c, trailing-c, fresh, paid))
                low, high = zeros, gains
                delays, passed = outgoing
            return Frame(tuple(tails), counts, w.size[left] & 1)
        except _Wrong:
            return None


class PositiveEdges(Edges):
    tapes = 7
    verifier = PositiveVerify
    advance = staticmethod(emit)

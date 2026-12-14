"""Count with both 011 and 111 hidden. See idle-history.md."""

from functools import cache

from idle_history import Frame, Idle, Tail, _Wrong, _check, step


def advance(tails):
    """Emit the edge word, gains, and two pairs of run lists."""
    following, events = step(tails)
    records = {}
    for i, t in enumerate(tails):
        e = events.get((i, 0))
        if e is None or (e.occupied and e.right):
            continue
        records[i, 0] = e
        if not e.occupied:
            continue
        l, c, d = events[i, 1]
        records[i, 1] = (l, c)
        for j, flag, amount in ((2, l, c+d-1), (4, t.fresh, t.x-1)):
            if amount:
                records[i, j] = (flag, amount)
            if flag:
                records[i, j+1] = (c, amount)
    return following, records


class EdgesVerify:
    """Check selected histories. None means a wrong or missing record."""

    def __init__(self, words, n):
        self.w = w = words
        self.n = n
        letter = w.letter

        @cache
        def census(a, fresh):
            # No tests on unused letters during binary search.
            if not a:
                return fresh, (0,)*6
            if w.children[a]:
                l, r = w.children[a]
                mid, u = census(l, fresh)
                end, v = census(r, mid)
                return end, tuple(x+y for x, y in zip(u, v))
            s, y, _, p, give = w.value[a]
            return int(not s), (1, int(bool(s)), int(bool(p)), int(s and not y),
                                int(bool(give)), int(bool(s and fresh)))

        @cache
        def duration(b):
            if not b:
                return 0
            if w.children[b]:
                return sum(duration(c) for c in w.children[b])
            return max(0, w.value[b][1])

        @cache
        def ones(k):
            _check(0 <= k <= n)
            return w.build([1]*k)

        def lift(outputs):
            """Memoize a bounded-state scan, returning several grammar nodes."""
            def wrap(rule):
                @cache
                def run(word, state):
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

        @lift(10)
        def edge(e, state):
            head, last, old, drop, fresh, right = state
            s, y, u, p, give = e
            _check(s == old and all(b in (0, 1) for b in e))
            _check(not (s and u) and (s or not (give or p)))
            _check(right == (u or p))
            _check(not head or (s and y))
            _check(not last or not (u or p or give))
            l = int(s and not y)
            out = [letter(l) if s else 0,
                   letter((give, p)) if not u else 0,
                   letter(1) if u else letter(0) if p else 0,
                   letter((y, drop)) if not s else 0]
            for flag, status in ((l, p), (fresh, give)):
                out += [letter(flag) if status else 0,
                        letter(status) if s and flag else 0,
                        letter(status) if s and not flag else 0]
            return (head, last, y, l, int(not s), u or give), tuple(out)

        @lift(8)
        def gain(e, state):
            fresh, initial = state
            l, c = e
            _check(l in (0, 1) and 0 <= c < n and (not initial or not (l or c)))
            out = [letter(l), w.join(ones(c), letter(1-l))]
            for flag, amount in ((l, c), (fresh, n-1 if initial else c)):
                out += [letter(c) if flag else 0,
                        letter(int(amount > 0)) if not flag else 0,
                        letter(amount) if not flag and amount else 0]
            return (l, False), tuple(out)

        @lift(5)
        def runs(e, _):
            flag, a = e
            _check(flag in (0, 1) and 0 < a < n)
            return None, (letter(flag), letter(a) if flag else 0,
                          letter(a) if not flag else 0, letter(a),
                          letter(1) if a == n-1 else 0)

        @lift(4)
        def marked(e, _):
            c, a = e
            _check(0 <= c <= a < n)
            return None, (letter(c), letter(int(a > 0)), letter(a) if a else 0,
                          letter(a+1-c))

        self.census, self.duration = census, duration
        self.ones = ones
        self.edge, self.gain, self.runs, self.marked = edge, gain, runs, marked

    def select(self, tapes, ticks, fresh):
        w = self.w

        def request(k):
            a = w.slice(tapes[0], 0, k)
            return self.census(a, fresh)[1]

        lo, hi = 0, min(w.size[tapes[0]], ticks)
        while lo < hi:
            mid = (lo+hi+1)//2
            sizes = request(mid)
            fits = all(0 <= s <= w.size[t] for s, t in zip(sizes, tapes))
            if fits and mid+self.duration(w.slice(tapes[2], 0, sizes[2])) <= ticks:
                lo = mid
            else:
                hi = mid-1
        return [w.slice(t, 0, s) for s, t in zip(request(lo), tapes)]

    def prefix(self, data, ticks, *, unique=True):
        w, n = self.w, self.n
        if type(ticks) is not int or ticks < 0:
            raise ValueError('bad prefix length')
        counts, tails = {}, []

        def same(a, b):
            _check(w.equal(a, b))

        def trim(a):
            _check(a)
            return w.slice(a, 0, w.size[a]-1)

        try:
            for i in range(n):
                head, last = i == 0, i == n-1
                tapes = self.select([data.get((i, j), 0) for j in range(6)],
                                    ticks, int(not head))
                for j, v in enumerate(tapes):
                    counts[i, j] = w.size[v]
                a, f = tapes[:2]
                if head and ticks:
                    _check(a and w.at(a, 0) == (1, 1, 0, 0, int(n > 1)))
                state = head, last, int(head), 0, int(not head), 0
                (_, _, s, drop, empty, right), e = self.edge(a, state)
                _, g = self.gain(f, (int(not head), head))
                left, zeros, gains, births = e[:4]
                flags, expanded = g[:2]
                same(left, flags)
                outgoing, incoming = [], []
                # The same projection test handles elapsed time (j=0)
                # and mass transfers (j=1). See the two rows in the note.
                for j in range(2):
                    _, k = self.runs(tapes[2*j+2], None)
                    _, m = self.marked(tapes[2*j+3], None)
                    flag, on, off = e[4+3*j:7+3*j]
                    marked_c, plain, positive = g[2+3*j:5+3*j]
                    labels, marked_out, plain_out, sent, roots = k
                    inc, status, nonzero, received = m
                    same(flag, labels)
                    same(on, status)
                    same(off, plain)
                    same(marked_c, inc)
                    same(positive, plain_out)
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
                if head:
                    c = trailing
                else:
                    # At U=0, compare both bits. For U=1 keep only the
                    # 01 marks and a separator just after every 11 run.
                    same(low, births)
                    observed = trim(expanded) if drop else expanded
                    c = w.size[high]-w.size[observed]
                    _check(0 <= c <= trailing)
                    same(high, w.join(observed, self.ones(c)))
                    same(delays, trim(incoming[0]) if drop else incoming[0])
                    if fresh:
                        _check(passed)
                        base = w.at(passed, w.size[passed]-1)
                        passed = trim(passed)
                    same(passed, incoming[1])
                tails.append(Tail(base+c if s else 0, c, trailing-c, fresh))
                low, high = zeros, gains
                delays, passed = outgoing
            return Frame(tuple(tails), counts, w.size[f] & 1)
        except _Wrong:
            return None


class Edges(Idle):
    tapes = 6
    verifier = EdgesVerify
    advance = staticmethod(advance)

    def horizon(self, words, data, time, base):
        # The next head event, including any wait, takes at most n ticks.
        return time + self.verify.n * (1 + words.size[data[0, 0]]-base[0, 0])-1

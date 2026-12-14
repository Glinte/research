"""Verify five separate even-width tapes with no paired duration and flag."""

from functools import cache
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

from additive_history import match
from idle_edges import Edges
from idle_history import Frame, _check, _Wrong
from local_history import Predictor

split = run_path(str(Path(__file__).with_name('rank-single-reflect-even.py')))
progressions = run_path(str(Path(__file__).with_name('rank-product-progressions.py')))


class Active(NamedTuple):
    x: int
    gains: int = 0
    idle: int = 0
    fresh: int = 0
    paid: int = 0
    arrival: int = 0


def emit(tails):
    following, events = split['emit'](tails)
    values, records = [], {}
    for i, t in enumerate(tails):
        h = getattr(t, 'arrival', 0)
        for j in (0, 2, 4):
            if (i, j) in events:
                records[i, j] = events[i, j]
        if (i, 5) in events:
            h = events[i, 5][1]
        if (i, 3) in events:
            a, b, _ = events[i, 3]
            records[i, 1] = a, b
            records[i, 3] = a, h
            h = 0
        values.append(Active(*following[i], h))
    return tuple(values), records


def join_if_small(w, a, flags, limit):
    """Construct the paired word only up to the allowed predictor work."""
    h = Predictor(w)
    size = w.size[a]
    i = 0
    for _ in range(limit):
        if i == size:
            break
        proposal = h.propose()
        if proposal:
            n = min(size-i, proposal.length)
            for root in (a, flags):
                n = w.common(root, proposal.start, root, i, n)
            if n:
                h.copy(proposal.start, n)
                i += n
            if i == size or n == proposal.length:
                continue
        h.put((w.at(a, i), w.at(flags, i)))
        i += 1
    return h.data if i == size else None


class TransferTest:
    """Lists use the visible time and mass clocks, respectively."""

    def __init__(self, words):
        self.w = w = words

        @cache
        def image(root, field):
            if not root:
                return 0
            if w.children[root]:
                a, b = w.children[root]
                return w.join(image(a, field), image(b, field))
            entry = w.value[root]
            if field == 'tag':
                return w.letter((0, entry))
            if field == 'neg':
                return w.letter(-entry)
            if field == 'selected':
                value, chosen = entry
                return w.letter(value) if chosen else 0
            flag, last, first = entry
            if field == 'bit':
                return w.letter(flag)
            if field in ('last', 'first'):
                return w.letter(last if field == 'last' else first) if flag else 0
            return w.letter(flag*(last if field == 'padded_last' else first))

        @cache
        def count(flags):
            if not flags:
                return 0
            if w.children[flags]:
                return sum(count(x) for x in w.children[flags])
            return w.value[flags]

        self.image, self.count = image, count
        self.progressions = self.joined = self.splits = 0

    def select(self, flags, index):
        w, at = self.w, 0
        while w.children[flags]:
            a, b = w.children[flags]
            if index < self.count(a):
                flags = a
            else:
                index -= self.count(a)
                at += w.size[a]
                flags = b
        return at

    def certify(self, widths, labels, scale):
        """Check excess + opposite initial amount = final amount on I hits."""
        w, image = self.w, self.image
        masks = [image(x, 'bit') for x in labels]
        n = self.count(masks[0])
        _check(n == self.count(masks[1]))
        for x, y in zip(widths, masks):
            _check(w.size[x] == w.size[y])
        if not n:
            return True
        if n <= 64:
            for i in range(n):
                j, k = (self.select(m, i) for m in masks)
                _check(w.at(widths[0], j)+w.at(labels[1], k)[2] == w.at(labels[0], j)[1])
            return True
        stack = [(0, n)]
        budget = scale*(1+n.bit_length())
        while stack:
            lo, hi = stack.pop()
            parts = []
            for a, b, c in zip(widths, masks, labels):
                start = self.select(b, lo)
                end = self.select(b, hi-1)+1
                parts.append(tuple(w.slice(x, start, end) for x in (a, b, c)))
            for side in range(2):
                a, b, c = parts[side]
                _, d, e = parts[1-side]
                if w.equal(b, d):
                    roots = (image(a, 'tag'), image(b, 'tag'), image(e, 'padded_first'),
                             image(image(c, 'padded_last'), 'neg'))
                    if progressions['certify'](w, roots, 0, w.size[b], scale):
                        self.progressions += 1
                        break
                joint = join_if_small(w, a, b, scale)
                if joint is not None:
                    self.joined += 1
                    result = match(w, image(joint, 'selected'), image(e, 'first'), image(c, 'last'))
                    _check(result.length == hi-lo)
                    break
            else:
                if not budget or hi-lo == 1:
                    return False
                budget -= 1
                self.splits += 1
                mid = (lo+hi)//2
                stack.extend(((mid, hi), (lo, mid)))
        return True


class Verify(split['SplitVerify']):
    def __init__(self, words, n):
        super().__init__(words, n)
        w, letter = words, words.letter
        self.test = TransferTest(w)
        self.scale = 1

        @cache
        def census(root, fresh):
            end, (length, _, time, drops, mass, _, _) = old(root, fresh)
            return end, (length, drops, time, drops, mass)

        old, self.census = self.census, census

        @cache
        def reverse(root):
            if not root or not w.children[root]:
                return root
            a, b = w.children[root]
            return w.join(reverse(b), reverse(a))

        @cache
        def check_bits(root, fresh):
            if not root:
                return fresh
            if w.children[root]:
                a, b = w.children[root]
                return check_bits(b, check_bits(a, fresh))
            s, y, _, positive, give = w.value[root]
            if s:
                _check(not y or give)
                _check(fresh or positive)
            return not s

        @cache
        def arrivals(root):
            if not root:
                return (0,)*5
            if w.children[root]:
                a, b = w.children[root]
                return tuple(w.join(x, y) for x, y in zip(arrivals(a), arrivals(b)))
            a, b = w.value[root]
            _check(0 <= a and 1 <= b <= n)
            active = a+b > 1
            return (letter(a), letter(b), letter(int(active)), letter(a+b) if active else 0,
                    letter(b-1) if active else 0)

        @cache
        def groups(root, mass, first=-1):
            if not root:
                return first, 0, 0
            if w.children[root]:
                a, b = w.children[root]
                mid, u, v = groups(a, mass, first)
                end, x, y = groups(b, mass, mid)
                return end, w.join(u, x), w.join(v, y)
            l, amount, f = w.value[root]
            if mass:
                l, f = f, l
            # A missing initial zero is a discharge, contributing one tick.
            value = letter(1+amount+int(first < 0 and not f))
            if first < 0:
                first = amount if f else 0
            if not l:
                return first, value, 0
            return -1, w.join(value, letter(0)), letter((1-f, amount, first))

        @cache
        def pending(root):
            """Length from the last mass group start, or zero if none."""
            if not root:
                return 0
            if w.children[root]:
                a, b = w.children[root]
                if pending(b):
                    return pending(b)
                return w.size[b]+pending(a) if pending(a) else 0
            return w.value[root][2]

        self.reverse, self.check_bits = reverse, check_bits
        self.arrivals, self.groups, self.pending = arrivals, groups, pending

    def refine(self):
        self.scale *= 2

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

        def sums(root):
            x, values, rest = self.sums(root)
            if x is not None:
                values = w.join(w.letter(x), values)
            return values, rest

        try:
            for i in range(n):
                head, last = i == 0, i == n-1
                tapes = self.select([data.get((i, j), 0) for j in range(5)],
                                    ticks, int(not head))
                for j, v in enumerate(tapes):
                    counts[i, j] = w.size[v]
                a, dt, kt, hm, km = tapes
                if head and ticks:
                    _check(a and w.at(a, 0) == (1, 1, 0, 0, 1))
                state = head, last, int(head), 0, int(not head), 0
                (_, _, s, drop, empty, right), e = self.edge(a, state)
                left, zeros, gains, births = e[:4]
                _, (tl, ml, _, _, _, q00, _) = self.events(a, (int(not head), head))
                _, (lt, sent, _, t00, *_) = self.runs(kt)
                _, (lm, given, roots, m00, *_) = self.runs(km)
                same(tl, lt)
                same(ml, lm)
                same(m00, w.join(w.letter(n-1), t00) if head and ticks else t00)
                trailing = ticks-w.size[a]-self.duration(kt)
                _check(not trailing or (s and right and not last and trailing < n))
                fresh = int(s and empty)
                base = n if head and not ticks else 1
                paid = stored = 0
                if head:
                    same(e[6], q00)
                    c = trailing
                    if unique:
                        _check(w.size[roots] == int(ticks > 0))
                else:
                    self.check_bits(a, True)
                    span, d, dt_bit, dt_sum, bt = self.arrivals(dt)
                    mirror, h, hm_bit, hm_sum, bh = self.arrivals(hm)
                    same(span, mirror)
                    same(e[5], dt_bit)
                    same(low, births)
                    complete, end = sums(high)
                    if drop:
                        complete = w.join(complete, w.letter(end))
                        end = 0
                    same(complete, span)
                    same(delays, trim(d) if drop else d)
                    arrival = 0
                    if s:
                        _check(passed)
                        arrival = w.at(passed, w.size[passed]-1)
                        passed = trim(passed)
                    same(passed, h)

                    initial, weights, time_labels = self.groups(kt, False)
                    durations, rest = sums(weights)
                    same(durations, dt_sum)
                    mass_flags = e[8]
                    if s and not fresh:
                        # The last group is incomplete in both readings.
                        paid = rest or 1
                        stored = arrival
                        count = self.pending(km)
                        _check(count)
                        cut = w.size[km]-count
                        _check(w.at(km, cut)[1] == max(0, initial)+arrival-1)
                        km = w.slice(km, 0, cut)
                        mass_flags = trim(mass_flags)
                    else:
                        _check(not rest)
                    same(mass_flags, hm_bit)
                    _, weights, mass_labels = self.groups(self.reverse(km), True)
                    totals, rest = sums(weights)
                    _check(not rest)
                    same(self.reverse(totals), hm_sum)
                    _check(self.test.certify((bt, bh),
                                             (time_labels, self.reverse(mass_labels)),
                                             self.scale))
                    c = end-paid
                    _check(0 <= c <= trailing)
                    if fresh:
                        base = arrival
                tails.append(Active(base+c if s else 0, c, trailing-c, fresh, paid, stored))
                low, high, delays, passed = zeros, gains, sent, given
            return Frame(tuple(tails), counts, w.size[left] & 1)
        except _Wrong:
            return None


class Five(Edges):
    tapes = 5
    verifier = Verify
    advance = staticmethod(emit)

"""Count on the episodes visible in the outgoing flux."""

from functools import cache
from typing import NamedTuple

from additive_history import match
from idle_history import Frame, _check, _Wrong
from level_history import Check
from local_history import Predictor, inverse
from rank_disjoint import Disjoint
from rank_positive import Positive, _scan
from rank_product_sum import ProductSum
from rank_relation import Relation


class Site(NamedTuple):
    x: int
    birth: int = 0
    age: int = 0
    absence: int = 0
    paid: int = 0
    waiting: int = 0


def step(tails, *, waits=False):
    row = tuple(t.x for t in tails)
    out = inverse(row)
    states, records = [Site(out[0])], {(0, 0): (1, 1, 0, 0)}
    for j in range(1, len(row)):
        x = row[j]
        s, nxt = int(x > 0), int(out[j] > 0)
        a = int(s and row[j-1] > 0)
        large = int(not s and out[j] > 1 and (not waits or out[j-1] > 0))
        records[j, 0] = (s, nxt, a, large)
        if not s:
            if nxt:
                records[j, 1] = out[j]
            states.append(Site(out[j], out[j]))
            continue
        _, h, age, absence, paid, waiting = tails[j]
        absence += 1-a
        empty = j+1 == len(row) or not row[j+1]
        if waits:
            if not age:
                waiting = int(h == 1 and empty)
            records[j, 0] = (s, nxt, a, waiting)
            visible = 1-waiting
        else:
            visible = int(h > 1 or age > 0 or nxt)
        if visible and empty:
            records[j, 2] = (x-1, 1-paid, 1-nxt)
            paid = 1
        if not nxt:
            records[j, 3] = (absence, h, visible)
        states.append(Site(out[j], h, age+1, absence, paid, waiting) if nxt else Site(0))
    return tuple(states), records


class _Left(NamedTuple):
    s: int = 0
    continuing: int = 0
    big: int = 0
    hits: int = 0
    hidden: int = 0
    parity: int = 0
    waiting: int = 0


class _Incoming(NamedTuple):
    visible: int
    drops: int
    big: int
    lengths: int
    tags: int
    hits: int
    gaps: int


class _Right(NamedTuple):
    active: int = 0
    paid: int = 0
    gamma: int = 0


class _Outgoing(NamedTuple):
    visible: int
    drops: int
    labels: int
    initial: int
    interior: int
    last: int
    sends: int
    elapsed: int


class _Amounts(NamedTuple):
    labels: int
    initial: int
    interior: int
    last: int
    weights: int
    sent: int


class _Episodes(NamedTuple):
    amounts: int
    tags: int
    absence: int
    reflected: int
    visible_absence: int


class _Head(NamedTuple):
    sent: int


class _GapFlags(NamedTuple):
    flags: int


class _Centered(NamedTuple):
    weight: int


def _centered_scan(words, modulus, *, reflected):
    """Sum interior weights and double the first C run or last transfer."""
    @_scan(words, _Centered)
    def scan(letter, state):
        value, drop = letter
        if drop:
            if state is None:
                return None, _Centered(-1)
            extra = 2*(value-1) if reflected else 0
            return None, _Centered((state+extra) % modulus)
        if state is None:
            total = 1 if reflected else 2*value-1
        else:
            total = state+value
        return total % modulus, _Centered(None)
    return scan


def _links(letter, after):
    u, nxt, hit, _ = letter
    return u, nxt, hit, after[2]


def _big(h):
    return int(h > 1)


def _ordinary_big(record):
    a, h, _ = record
    return int(not a and h > 1)


def _last_discharge(b, gamma, q):
    # The sole discharge is checked by the episode total alone.
    return gamma == q == -1 or gamma >= 0 and q >= 0 and gamma == b-1+q


def _multiple(last):
    return int(last >= 0)


def _interior_gap(before, after):
    (hidden, multiple), (_, sends) = before
    (_, following), (long, _) = after
    if multiple and following:
        return hidden
    # A sole discharge sends precisely for reflected length > 1.
    # The next sole discharge starts with U present iff length > 1.
    _check(not (hidden and (long if multiple else sends)))
    return None


def _interior_send(last, following):
    return int(last > 0) if last >= 0 and following >= 0 else None


def _masked_hit(pair):
    return (pair[0]-1)*pair[1]


def _masked_absence(pair):
    return pair[0]*pair[1]


def _masked_last(last):
    return max(0, last)


def _minus_one(value):
    return value-1


def _negate(value):
    return -value


def _pair(w, left, right, budget):
    """Build the exact paired word or give up after this many prediction rounds."""
    n = w.size[left]
    _check(w.size[right] == n)
    history = Predictor(w)
    i = 0
    while i < n:
        if not budget:
            return None
        budget -= 1
        offer = history.propose()
        if offer is not None:
            length = min(offer.length, n-i)
            for word in (left, right):
                length = w.common(word, offer.start, word, i, length)
            if length:
                history.copy(offer.start, length)
                i += length
            if i == n or length == offer.length:
                continue
        history.put((w.at(left, i), w.at(right, i)))
        i += 1
    return history.data


class Verify(Check):
    waits = False

    def __init__(self, words, n):
        if n < 1:
            raise ValueError('positive width required')
        if not self.waits and n % 2:
            raise ValueError('positive even width required')
        super().__init__(words)
        self.n = n
        self.scale = 0
        self.refine()
        modulus = 2*n+1
        self.reduce_absence = lambda a: a % modulus
        self.center_runs = _centered_scan(words, modulus, reflected=False)
        self.center_amounts = _centered_scan(words, modulus, reflected=True)

        @_scan(words, _GapFlags)
        def gap_flags(letter, state):
            s, nxt, a, mark = letter
            long, large = state
            large = int(large or not a) if s else mark
            drop = s and not nxt and not mark
            flags = (long, large) if drop and (long or large) else None
            return (s*nxt, large), _GapFlags(flags)

        self.gap_flags = gap_flags

        @_scan(words, _Incoming)
        def incoming(letter, state):
            s, nxt, a, mark = letter
            _check(all(x in (0, 1) for x in letter))
            big, waiting = (1-s)*mark, s*mark
            born = (1-s)*nxt
            _check(s == state.s and a <= s and big <= born)
            _check(not state.hits or a)
            hits = state.hits+a
            _check(hits < n)
            drop = s*(1-nxt)
            _check(drop <= a)
            if self.waits:
                _check(not state.continuing or state.waiting == waiting)
                _check(not waiting or (not state.big and a == drop))
                visible = s-waiting
            else:
                _check(not waiting)
                visible = int(s and (state.big or state.continuing or nxt))
            start = visible and not state.continuing
            hidden = 0 if start else int(state.hidden or (s and not visible))
            end = _Left(nxt, s*nxt, state.big*nxt if s else big,
                        hits*nxt, hidden, state.parity ^ s, waiting*nxt)
            return end, _Incoming(visible, visible*drop, big if born else None,
                                  (s-a, drop), visible if drop else None,
                                  hits if visible and drop else None,
                                  state.hidden if start else None)

        @_scan(words, _Outgoing)
        def outgoing(letter, state):
            u, nxt, c, after = letter
            send = (1-u)*nxt
            v = int(c or send or state.gamma)
            _check(v or not state.active)
            if c:
                _check(u and state.gamma+1 < n)
                return _Right(1, state.paid, state.gamma+1), _Outgoing(1, 0, *([None]*6))
            if not v:
                return _Right(), _Outgoing(0, 0, *([None]*6))
            _check(not u)
            fresh, drop = 1-state.paid, 1-after
            _check(drop or send)
            end = _Right() if drop else _Right(1, 1)
            g = state.gamma
            return end, _Outgoing(1, drop, (fresh, drop, send), g if fresh else None,
                                  g if not fresh and not drop else None,
                                  (-1 if fresh else g) if drop else None,
                                  send if drop else None, (0 if drop else 1+g, drop))

        @_scan(words, _Amounts)
        def amounts(letter, state):
            q, fresh, drop = letter
            _check(0 <= q < n and fresh in (0, 1) and drop in (0, 1))
            return state, _Amounts((fresh, drop, int(q > 0)), q if fresh else None,
                                   q if not fresh and not drop else None,
                                   (-1 if fresh else q) if drop else None,
                                   (q+1, drop), q or None)

        @_scan(words, _Episodes)
        def episodes(letter, state):
            a, h, v = letter
            _check(a >= 0 and 1 <= h < n and v in (0, 1))
            _check(v or h == 1)
            return state, _Episodes(h, v, a, (a+h) if v else None, a if v else None)

        @_scan(words, _Head)
        def head(letter, state):
            x, first, unique = state
            u, nxt, c, _ = letter
            _check(c == u and (first or not unique or x < n))
            after = 1+u*x
            _check(after <= n and (u or nxt == int(x > 1)))
            return (after, False, unique), _Head(x-1 if not u and x > 1 else None)

        @cache
        def sums(node):
            # Return the weight through the first end, all subsequent
            # complete sums, and the remaining weight. A join completes
            # at most one sum, even for an exponentially long episode.
            if not node:
                return None, 0, 0
            if not words.children[node]:
                value, stop = words.value[node]
                return (value, 0, 0) if stop else (None, 0, value)
            l, r = words.children[node]
            first, a, left = sums(l)
            other, b, right = sums(r)
            if other is None:
                return first, a, left+right
            if first is None:
                return left+other, b, right
            return first, words.join(words.join(a, words.letter(left+other)), b), right

        self.incoming, self.outgoing = incoming, outgoing
        self.amounts, self.episodes, self.head, self.sums = amounts, episodes, head, sums

    def refine(self):
        self.scale = max(1, 2*self.scale)
        self.gaps = Disjoint(self.w, self.scale)
        self.multiple_gaps = Disjoint(self.w, self.scale)
        self.last = Relation(self.w, self.scale, _last_discharge)
        self.centered = Relation(self.w, self.scale, self.centered_test)
        self.product = ProductSum(self.w, self.scale)

    def centered_test(self, a, runs, amounts):
        if runs < 0 or amounts < 0:
            return runs == amounts == -1
        # Half the unreduced discrepancy is q+b-1-gamma, strictly
        # smaller in magnitude than this odd modulus.
        return (runs+amounts-2*a) % (2*self.n+1) == 0

    def centered_check(self, elapsed, weights, absence):
        a = self.image(absence, self.reduce_absence)
        runs = self.center_runs(elapsed)[1].weight
        amounts = self.center_amounts(weights)[1].weight
        return self.centered.certify(a, runs, amounts)

    def totals(self, node):
        first, rest, tail = self.sums(node)
        if first is None:
            return 0, tail
        return self.w.join(self.w.letter(first), rest), tail

    def gap_check(self, gaps, tape, right, q):
        w = self.w
        ok = self.gaps.certify(gaps, w.join(w.letter(0), right.sends))
        if ok is not None:
            return ok
        # Ignore the leading gap at the root and compare the last gap
        # directly. Its next visible episode may still be unfinished.
        n = w.size[right.sends]
        _check(w.size[gaps] == n+1 and w.size[q.last] == n)
        if n and w.at(gaps, n) and w.at(right.sends, n-1):
            return False
        if n < 2:
            return True
        hidden = w.slice(gaps, 1, n+1)
        pair = _pair(w, hidden, self.image(q.last, _multiple), self.scale)
        if pair is None:
            return None
        flags = self.gap_flags(tape, (0, 0))[1].flags
        data = _pair(w, pair, flags, self.scale)
        if data is None:
            return None
        h = self.image(data, _interior_gap, pairs=True)
        t = self.image(q.last, _interior_send, pairs=True)
        return self.multiple_gaps.certify(h, t)

    def last_check(self, left, right, q, d):
        ok = self.last.certify(left.hits, right.last, q.last)
        if ok is not None:
            return ok
        # The discharge labels already agree. Either small joint pair
        # suffices, even if the three aligned readings do not compress.
        many = self.image(right.last, _multiple)
        last = self.image(q.last, _masked_last)
        n = self.w.size[many]
        pair = _pair(self.w, left.hits, many, self.scale)
        if pair is not None:
            g = self.image(right.last, _masked_last)
            return match(self.w, self.image(pair, _masked_hit), last, g).length == n
        pair = _pair(self.w, d.visible_absence, many, self.scale)
        elapsed, _ = self.totals(right.elapsed)
        if pair is not None:
            return match(self.w, elapsed, last, self.image(pair, _masked_absence)).length == n
        # On a true lap these two discharge summaries are reversals.
        # See rank-visible-amount.md for the single-pair bound.
        ok = self.centered_check(right.elapsed, q.weights, d.visible_absence)
        if ok is not None:
            return ok
        # The same two products can also be checked without constructing
        # either paired grammar. Only difficult pair factors are charged.
        ok = self.product.certify(d.visible_absence, many, elapsed, last)
        if ok is not None:
            return ok
        g = self.image(right.last, _masked_last)
        return self.product.certify(self.image(left.hits, _minus_one), many,
                                    g, self.image(last, _negate))

    def same(self, a, b):
        _check(self.w.equal(a, b))

    def constant(self, symbol, size):
        w = self.w
        unit, result = w.letter(symbol), 0
        while size:
            if size & 1:
                result = w.join(result, unit)
            size //= 2
            unit = w.join(unit, unit)
        return result

    def prefix(self, data, ticks, *, unique=True):
        if type(ticks) is not int or ticks < 0:
            raise ValueError('nonnegative number of ticks required')
        n, w = self.n, self.w
        counts = dict.fromkeys(((j, k) for j in range(n) for k in range(4)), 0)
        if not ticks:
            return Frame((Site(n),)+(Site(0),)*(n-1), counts, 0)

        def take(j, k, length):
            node = data.get((j, k), 0)
            _check(w.size[node] >= length)
            counts[j, k] = length
            return w.slice(node, 0, length)

        try:
            tapes = [take(j, 0, ticks) for j in range(n)]
            tapes.append(self.constant((0, 0, 0, 0), ticks))
            self.same(tapes[0], self.constant((1, 1, 0, 0), ticks))
            (x, _, _), outputs = self.head(tapes[1], (n, True, unique))
            states = [Site(x)]
            sent = outputs.sent
            for j in range(1, n):
                end, left = self.incoming(tapes[j], _Left())
                active = end.continuing-end.waiting
                boundary = w.letter((0, 0, active, 0))
                links = self.image(w.join(tapes[j+1], boundary), _links, pairs=True)
                trail, right = self.outgoing(links, _Right())
                self.same(left.visible, right.visible)
                self.same(left.drops, right.drops)
                _check(active == trail.active)
                # Compare the leading gap too, with no transfer from the root.
                gaps = left.gaps
                if not active:
                    gaps = w.join(gaps, w.letter(end.hidden))

                h = take(j, 1, w.size[left.big])
                self.same(sent, h)
                q = self.amounts(take(j, 2, w.size[right.labels]))[1]
                sent = q.sent
                self.same(q.labels, right.labels)
                self.same(q.interior, right.interior)

                ends = take(j, 3, w.size[left.tags])
                d = self.episodes(ends)[1]
                self.same(d.tags, left.tags)
                absence, a = self.totals(left.lengths)
                self.same(d.absence, absence)
                _check(w.size[h] == w.size[left.tags]+end.s)
                self.same(d.amounts, w.slice(h, 0, w.size[left.tags]))
                if self.waits:
                    flags = self.image(ends, _ordinary_big)
                    if end.s:
                        birth = w.at(h, w.size[h]-1)
                        ordinary = a == 0 if end.continuing else states[-1].x > 0
                        flags = w.join(flags, w.letter(int(ordinary and birth > 1)))
                        _check(not end.waiting or birth == 1)
                    self.same(flags, left.big)
                else:
                    self.same(self.image(h, _big), left.big)
                reflected, _ = self.totals(q.weights)
                self.same(d.reflected, reflected)
                _check(self.gap_check(gaps, tapes[j], right, q))
                _check(self.last_check(left, right, q, d))

                if not end.s:
                    states.append(Site(0))
                    continue
                birth = w.at(h, w.size[h]-1)
                _check(1 <= birth < n and trail.gamma >= end.hits)
                if trail.paid:
                    first_q = w.at(q.initial, w.size[q.initial]-1)
                    first_c = w.at(right.initial, w.size[right.initial]-1)
                    _check(first_q == birth-1+first_c)
                pile = (1 if trail.paid else birth)+trail.gamma-end.hits
                _check(1 <= pile <= n)
                states.append(Site(pile, birth, a+end.hits, a, trail.paid, end.waiting))
            _check(not sent)
            return Frame(tuple(states), counts, end.parity if n > 1 else ticks % 2)
        except _Wrong:
            return None


class Visible(Positive):
    tapes = 4
    verifier = Verify
    advance = staticmethod(step)

    @staticmethod
    def horizon(words, data, time, base):
        return min(words.size[node] for (_, k), node in data.items() if not k)


class FluxVerify(Verify):
    """Mark silent ticks and large births with the left neighbor already present."""

    waits = True


class FluxVisible(Visible):
    """Allow a silent unit pile to persist for an arbitrary number of ticks."""

    verifier = FluxVerify

    @staticmethod
    def advance(tails):
        return step(tails, waits=True)

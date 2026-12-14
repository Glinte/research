"""A discharge counter with a constant alphabet on every separate tape."""

from functools import cache
from typing import NamedTuple

import carry_return_bits as bits
import carry_return_masks as masks
from carry_return_gaps import Run, require


GAIN, PLAIN, INC, HIGH, SUM, LEFT = range(6)


def advance(tails):
    n = len(tails)
    after, data = bits.advance(tails)
    for i, tail in enumerate(tails):
        if not tail.x:
            continue
        pulse = data.pop((i, masks.PENDING), None)
        if pulse == 1:
            data[i, (LEFT, 0)] = 1
        elif i == 0 or not tails[i-1].x:
            data[i, (LEFT, 0)] = 0
        if pulse is not None:
            for t in range(bits.width(n)):
                if pulse or (tail.gains+1) % (1 << t) == 0:
                    data[i, (SUM, t)] = pulse
        gain = data.pop((i, masks.GAIN), None)
        if gain is None:
            continue
        left, c = gain
        for t in range(bits.width(n)):
            b = (c >> t) & 1
            u = ((c-1) >> t) & 1 if c else -1
            data[i, (GAIN, t)] = left, b
            data[i, (PLAIN, t)] = left, u
            data[i, (INC, t)] = max(0, u), int(c > 0 and c % (1 << t) == 0)
            if not i:
                data[i, (HIGH, t)] = b, int(c >> (t+1) == (n-1) >> (t+1))
    return after, data


def present(e):
    return bits.active(e[1])


def low(e):
    return max(0, e[1])


def added(e):
    require(all(b in (0, 1) for b in e))
    return e[0] ^ e[1]


def carried(e):
    return e[0] & e[1]


@cache
def equals(b):
    def read(e):
        return int(e[1] and e[0] == b)
    return read


def ones(_):
    return 1


@cache
def select(mass, kind, n, t):
    """The first head mass uses n-1 although the first observed c is zero."""
    def read(previous, current):
        first = previous[0] < 0
        flag = (previous[1] if first else previous[0]) if mass else current[0]
        if kind == 0:
            return current[1] if flag else None
        if flag:
            return None
        u = current[1]
        if first and mass:
            u = ((n-2) >> t) & 1 if n > 1 else -1
        if kind == 1:
            return int(u >= 0)
        return u if u >= 0 else None
    return read


def bit_piece(e):
    return Run(0, e[1], 0, 1 if e[0] else None)


def action_piece(e):
    return Run(0, 1-e[0], 0, 1 if e[0] else None)


def pulse_piece(p):
    require(p in (0, 1))
    return Run(0, 1-p, p, 1 if p else None)


def zeros(run):
    return run.zeros


class Planes(NamedTuple):
    fields: tuple
    returns: int
    amounts: tuple
    counts: tuple


class Verify(bits.Verify):
    def gains(self, g, j, t):
        return g.fields[j][t]

    def roots(self, g, n):
        return 1+g.returns

    def grouped(self, word, rule):
        return self.groups.word(self.maps.image(word, rule), Run(0, 0, 0, 0))

    def planes(self, n, i, take, actions):
        w, image = self.w, self.maps.image
        length = w.size[actions]
        flags = image(actions, masks.left)
        marker = w.letter((-1, int(i > 0)))
        fields = ([], [])
        digits, counts, amounts, heads = [], [], [], []
        status = carry = 0
        for t in range(bits.width(n)):
            a = take((i, (GAIN, t)), length)
            b = take((i, (PLAIN, t)), length)
            inc = take((i, (INC, t)), length)
            self.same(image(a, masks.left), flags)
            self.same(image(b, masks.left), flags)
            d = image(a, bits.digit)
            if not t:
                carry = status = image(b, present)
            self.same(image(b, present), status)
            self.same(image(inc, masks.left), image(b, low))
            self.same(image(inc, bits.digit), carry)
            self.same(image(inc, added), d)
            carry = image(inc, carried)
            if not i:
                high = take((i, (HIGH, t)), length)
                self.same(image(high, masks.left), d)
                heads.append(high)
                require(not length or not w.at(d, 0))
            digits.append(w.size[image(d, bits.one)])
            counts.append(image(self.grouped(a, bit_piece), zeros))
            u, v = w.join(marker, a), w.join(marker, b)
            for j in range(2):
                fields[j].append(tuple(image(s, select(j, k, n, t), True)
                                       for k, s in enumerate((u, v, v))))
        require(not image(carry, bits.one))
        returns = 0
        if not i:
            equal = image(flags, ones)
            for t in reversed(range(len(heads))):
                self.same(image(heads[t], bits.digit), equal)
                equal = image(heads[t], equals(((n-1) >> t) & 1))
            returns = w.size[image(equal, bits.one)]
        total = 0
        for count in reversed(digits):
            total = 2*total+count
            amounts.append(total)
        return Planes(fields, returns, tuple(reversed(amounts)), counts)

    def pulses(self, take, i, actions, g, span):
        w, image = self.w, self.maps.image
        closed = w.size[image(actions, masks.closes)]
        key = i, (SUM, 0)
        base = g.amounts[0]+closed
        c = 0
        while c < span:
            x = take(key, base+c+1)
            if w.at(x, base+c):
                break
            c += 1

        def read(channel, t, size):
            extra = c >> t
            end = size+extra+(c < span)
            x = take((i, (channel, t)), end)
            suffix = w.build([0]*extra+[1]*int(c < span))
            self.same(w.slice(x, size, end), suffix)
            return self.grouped(w.slice(x, 0, size), pulse_piece)

        higher = image(g.counts[0], bits.zero)
        for t in reversed(range(len(g.amounts))):
            sums = read(SUM, t, g.amounts[t]+closed)
            now = image(sums, zeros)
            self.add(g.counts[t], image(higher, bits.twice), now)
            higher = now
        left = read(LEFT, 0, g.amounts[0]+w.size[actions])
        starts = image(self.grouped(actions, action_piece), zeros)
        self.add(starts, higher, image(left, zeros))
        return c, left

    def site(self, n, i, take, visits, both, unique):
        w, image = self.w, self.maps.image
        length = sum(w.size[x] for x in visits.values())
        actions = take((i, masks.DROP), length)
        require(not image(actions, masks.invalid_action))
        g = self.planes(n, i, take, actions)
        send, receive, total = self.clocks(n, i, take, actions, g, unique)
        span = both-total[0]
        require(0 <= span < n-i)
        if span:
            require(actions and w.at(actions, length-1)[1])
        c, left = self.pulses(take, i, actions, g, span)
        tags = self.thresholds(n, i, take, visits, actions)
        alone = g.amounts[0]+length-w.size[image(actions, masks.closes)]+c
        return masks.Site(actions, left, tags, total[1]-both, c, span, send, receive), alone

    def intervals(self, y, tail):
        w = self.w
        last = w.size[y.gains]-1
        closed = w.slice(y.gains, 0, last)
        left = w.at(y.gains, last).zeros
        if tail.x:
            return w.join(closed, w.letter(Run(0, left+tail.gains, tail.idle, 0)))
        require(not left)
        return closed


class Gains(bits.Digits):
    verifier = Verify
    advance = staticmethod(advance)

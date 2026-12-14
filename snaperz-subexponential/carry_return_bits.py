"""Check the discharge clocks by independent binary digits and short sums."""

from functools import cache

from additive_history import match
import carry_return_masks as masks
from carry_return_gaps import require


OUT, MARK, CARRY, FIRST, SECOND = range(5)


def width(n):
    return max(1, (n-1).bit_length())


def key(j, t, kind):
    """Negative channels keep all digit histories separate from gap records."""
    return -1-j-2*(5*t+kind)


def advance(tails):
    after, data = masks.advance(tails)
    bits = width(len(tails))
    for i in range(len(tails)):
        if (i, masks.DROP) not in data:
            continue
        for j in range(2):
            k = data.pop((i, masks.TIME+2*j), None)
            m = data.pop((i, masks.DELAY+2*j), None)
            if k is not None:
                flag, g = k
                for t in range(bits):
                    data[i, key(j, t, OUT)] = flag, ((g-1) >> t) & 1
            if m is None:
                continue
            c, g = m
            carry = int(g > 0)
            for t in range(bits):
                u = ((g-1) >> t) & 1 if g else 0
                a = ((g-c) >> t) & 1
                b = (c >> t) & 1
                data[i, key(j, t, MARK)] = u if g else -1
                if t:
                    data[i, key(j, t, CARRY)] = carry
                data[i, key(j, t, FIRST)] = a+b
                data[i, key(j, t, SECOND)] = u+carry
                carry = (u+carry-b)//2
            assert not carry
    return after, data


def flag(e):
    return e[0]


def digit(e):
    require(e[1] in (0, 1))
    return e[1]


def marked(e):
    return e[1] if e[0] else None


def plain(e):
    return e[1] if not e[0] else None


def active(e):
    require(e in (-1, 0, 1))
    return int(e >= 0)


def value(e):
    return max(0, e)


def present(e):
    return e if e >= 0 else None


def zero(_):
    return 0


def twice(x):
    return 2*x


def one(x):
    return 1 if x else None


@cache
def bit(t, offset=0):
    def read(x):
        return ((x-offset) >> t) & 1
    return read


@cache
def full(n):
    def select(x):
        return 1 if x == n-1 else None
    return select


class Verify(masks.Verify):
    def __init__(self, words):
        super().__init__(words)

        @cache
        def add(a, b, c):
            length = words.size[a]
            require(length == words.size[b] == words.size[c])
            if length <= 64:
                require(all(words.at(a, p)+words.at(b, p) == words.at(c, p)
                            for p in range(length)))
                return
            # Matching grammar cuts already give a small joint grammar.
            # Use additive matching only across different cuts.
            l, r = words.children[a]
            x, y = words.children[b]
            u, v = words.children[c]
            if words.size[l] == words.size[x] == words.size[u]:
                add(l, x, u)
                add(r, y, v)
                return
            require(match(words, a, b, c).length == length)

        self.add = add

    def gains(self, g, j, t):
        image = self.maps.image
        marked_c, plain_status, positive = g[2+3*j:5+3*j]
        return image(marked_c, bit(t)), plain_status, image(positive, bit(t, 1))

    def roots(self, g, n):
        return self.w.size[self.maps.image(g[7], full(n))]

    def clocks(self, n, i, take, actions, g, unique):
        w, image = self.w, self.maps.image
        seq = w.join(w.letter((int(i > 0), 0)), actions)
        send, receive, total = [], [], []
        for j in range(2):
            flags, on, off = (image(seq, masks.projection(j, t), True) for t in range(3))
            if j and not i and unique:
                require(self.roots(g, n) == 1 if n > 1 else w.size[actions] == 1)

            sent, received = [], []
            amount = w.size[flags]
            carry = on
            for t in range(width(n)):
                def read(kind):
                    return take((i, key(j, t, kind)), w.size[on])

                marked_c, plain_status, positive = self.gains(g, j, t)
                self.same(off, plain_status)
                out = take((i, key(j, t, OUT)), w.size[flags])
                self.same(image(out, flag), flags)
                self.same(image(out, plain), positive)
                d = image(out, digit)
                sent.append(d)
                amount += w.size[image(d, one)] << t

                tags = read(MARK)
                self.same(image(tags, active), on)
                self.same(image(tags, present), image(out, marked))
                u = image(tags, value)
                v, z = read(FIRST), read(SECOND)
                if t+1 < width(n):
                    following = take((i, key(j, t+1, CARRY)), w.size[on])
                else:
                    following = image(on, zero)
                self.add(u, carry, z)
                self.add(v, image(following, twice), z)
                received.append((marked_c, v))
                carry = following
            send.append(sent)
            receive.append(received)
            total.append(amount)
        return tuple(send), tuple(receive), total

    def transfers(self, x, y, tail):
        w = self.w
        last_b = x.actions and w.at(x.actions, w.size[x.actions]-1)[1]
        if tail.x:
            require(last_b and x.span == tail.idle)
        elif last_b:
            require(x.span)
        for j in range(2):
            for t, (d, (c, v)) in enumerate(zip(x.send[j], y.receive[j])):
                # The sending digit is the amount minus one. Complete a
                # trailing wait or remove a transfer with no discharge yet.
                if not j and last_b and not tail.x:
                    d = w.join(d, w.letter(((x.span-1) >> t) & 1))
                if j and tail.fresh:
                    final = tail.x-tail.gains-1
                    require(d and w.at(d, w.size[d]-1) == ((final >> t) & 1))
                    d = w.slice(d, 0, w.size[d]-1)
                self.add(c, d, v)


class Digits(masks.Thresholds):
    verifier = Verify
    advance = staticmethod(advance)

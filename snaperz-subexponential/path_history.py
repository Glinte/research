"""One three-bit visit word per lattice vertex of the binary Snaperz path."""

from functools import cache, partial
from itertools import accumulate
from typing import NamedTuple

from level_history import Check as Projections, Clocks, Frame


class Tile(NamedTuple):
    control: int
    carry: int
    right: int

    @property
    def output(self):
        return self.right if self.control else self.carry

    @property
    def sent(self):
        return self.carry if self.control else self.right

    @property
    def motion(self):
        return self.output-self.carry


def sweep(bits, trim=False):
    """Apply 110 <-> 101 at successive controls. Record the old path."""
    g, d = 0, bits[0]
    out, tiles = [], {}
    j = 0
    for i, b in enumerate(bits, 1):
        j += b
        c = bits[i] if i < len(bits) else 0
        z = Tile(g, d, c)
        if not trim or 2*j < len(bits):
            tiles[i, j] = z
        g, d = z.output, z.sent
        out.append(g)
    return tuple(out), tiles


def invalid(z):
    if any(bit not in (0, 1) for bit in z):
        return 1


def last_invalid(z):
    if z.carry or z.right:
        return 1


def first_invalid(z):
    if z.control or not z.carry:
        return 1


@cache
def send(c):
    return lambda x: (x.output, x.sent) if x.right == c else None


@cache
def receive(c):
    return lambda prev, x: (x.control, x.carry) if prev.carry == c else None


@cache
def forward(c, m):
    """What the right neighbor outputs, grouped by the left vertex's move."""
    def project(prev, y):
        return y.output if prev.carry == c and y.carry == c-m else None
    return project


@cache
def arrival(c, m):
    """The right bit on the next visit after a departure along the given edge."""
    def project(prev, z):
        if prev.motion != -m:
            return None
        if c != (int(m > 0) if m else prev.right):
            return None
        return z.right
    return project


def tail_fall(x):
    return 1 if x.carry and x.right else None


def tail_bit(x):
    if x.right and not x.motion:
        return 1-x.carry


def invalid_tail_arrival(prev, x):
    if prev.motion == 1 and not x.right:
        return 1


class Check(Projections):
    def __init__(self, words, trim=False):
        super().__init__(words)
        self.trim = trim

    def prefix(self, bits, offers, ticks, stop=False):
        """Check the offered prefixes for a walk from bits of length ticks."""
        if ticks < 1:
            raise ValueError('positive duration required')
        w, image = self.w, self.image
        length = len(bits)
        n = length//2
        old = tuple(accumulate(bits, initial=0))
        limit = n-int(self.trim)
        take = {1: ticks} if limit else {}
        falls = 0
        end = [0]
        counts, words = {}, {}
        # The number of visits to a vertex is routed by the preceding diagonal.
        for i in range(1, length+1):
            q = old[i]-falls
            falls = 0
            following = {}
            for j, need in take.items():
                key = i, j
                word = offers.get(key, 0)
                if need > w.size[word] or not (i+1)//2 <= j <= min(n, i):
                    return None
                node = w.slice(word, 0, need)
                if image(node, invalid):
                    return None
                if i == 1 and image(node, first_invalid):
                    return None
                if i == length and image(node, last_invalid):
                    return None
                counts[key], words[key] = need, node
                for c in (0, 1):
                    sent = image(node, send(c))
                    if sent:
                        if j+c <= limit:
                            following[j+c] = following.get(j+c, 0)+w.size[sent]
                        else:
                            # Only the very first vertex at height n can descend.
                            falls = w.size[image(node, tail_fall)]
                        q += c*w.size[sent] - w.size[image(sent, sent_one)]
            if q-end[-1] not in (0, 1) or not (i+1)//2 <= q <= min(i, n):
                return None
            end.append(q)
            take = following
        if stop:
            packed = ticks-sum(counts.get((n, j), 0) for j in range(1, n))
            if end[n] == n or packed != (old[n] == n):
                return None

        # A previous departure from the vertex reveals the next arrival.
        # Prefix each word with a synthetic previous departure. The initial
        # point has no arrival, encoded by a motion outside {-1,0,1}.
        after = tuple(b-a for a, b in zip(end, end[1:]))
        visits, arrivals = {}, {}
        keys = words.keys() | {(i, end[i]) for i in range(1, length+1) if end[i] <= limit}
        for i, j in keys:
            node = words.get((i, j), 0)
            if j == old[i]:
                if not node or w.at(node, 0).right != (bits[i] if i < length else 0):
                    return None
                before = Initial(bits[i-1])
            else:
                before = Tile(1, int(j > old[i]), int(j < old[i]))
            visits[i, j] = w.join(w.letter(before), node)
            if j == end[i]:
                last = w.at(node, w.size[node]-1) if node else before
                if last.carry != after[i-1]:
                    return None
                terminal = Tile(0, after[i-1], after[i] if i < length else 0)
                arrivals[i, j] = w.join(visits[i, j], w.letter(terminal))
            else:
                if w.at(node, w.size[node]-1).motion != (1 if end[i] > j else -1):
                    return None
                arrivals[i, j] = visits[i, j]
            if j == n-1 and image(arrivals[i, j], invalid_tail_arrival, True):
                return None

        # Each pair of adjacent diagonals certifies both the scan message
        # on this tick and the right bit to be read on the following tick.
        for (i, j), node in words.items():
            if i == length:
                continue
            for c in (0, 1):
                if j+c > limit:
                    # For a stay just before the final one its output is
                    # known. A rise leads out of the retained triangle.
                    if not w.equal(image(node, tail_bit),
                                   image(arrivals[i, j], arrival(1, 0), True)):
                        return None
                    continue
                y = visits.get((i+1, j+c), 0)
                if not w.equal(image(node, send(c)), image(y, receive(c), True)):
                    return None
                for m in ((0, 1) if c else (-1, 0)):
                    z = arrivals.get((i, j+m), 0)
                    if not w.equal(image(y, forward(c, m), True),
                                   image(z, arrival(c, m), True)):
                        return None
        return Frame(after, counts)


class Initial(NamedTuple):
    carry: int

    @property
    def motion(self):
        return 2


def sent_one(pair):
    return 1 if pair[1] else None


class PackedCheck(Check):
    """The vertices of the first departure specify the entire initial path."""

    def horizon(self, size, offers):
        return self.w.size[offers[1, 1]]

    def prefix(self, first, offers, ticks):
        q = (0,) + tuple(j for i, j in sorted(first))
        if self.trim:
            n = q[-1]+1
            q += (n,)*(2*n+1-len(q))
        bits = tuple(b-a for a, b in zip(q, q[1:]))
        return super().prefix(bits, offers, ticks, stop=True)


class Paths(Clocks):
    """Predict and verify a packed lap on separately timed binary vertices."""

    def __init__(self, trim=True):
        super().__init__()
        self.checker = partial(PackedCheck, trim=trim)
        self.step = partial(sweep, trim=trim)

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        period = self.discover((1,)*n+(0,)*n)
        last = self.histories.get((2*n-2, n-1))
        count = self.words.size[last.data] if last else 0
        # The omitted departure is (1,n-1,0,...), terminal only at n=2
        # among widths n>=2. Width one has no half-turn.
        epsilon = (count + (n == 2)) % 2
        return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-n+1)

"""Count local native predecessors by independent groups in a cyclic word."""

from collections import Counter
from dataclasses import dataclass

from cut_time_native_blocks import D, U, J, _order


@dataclass(frozen=True)
class Group:
    """D^left, tokens occupying span ticks, U^right."""

    left: int = 0
    span: int = 0
    right: int = 0
    peak_slot: bool = False

    def then(self, other):
        return Group(self.left+other.left, self.span+other.span,
                     self.right+other.right, self.peak_slot or other.peak_slot)

    @property
    def delta(self):
        return self.left-self.right


@dataclass(frozen=True)
class _Series:
    delta: int
    groups: Counter

    def then(self, other):
        groups = self.groups.copy()
        for (offset, g), n in other.groups.items():
            groups[offset+self.delta, g] += n
        return _Series(self.delta+other.delta, groups)

    @classmethod
    def one(cls, g):
        return cls(g.delta, Counter({(0, g): 1}))


_EMPTY = _Series(0, Counter())


@dataclass(frozen=True)
class _Part:
    """First and last fragments plus whole intervening groups."""

    first: Group
    middle: _Series = _EMPTY
    last: Group | None = None

    def then(self, other):
        if self.last is None:
            return _Part(self.first.then(other.first), other.middle, other.last)
        end = self.last.then(other.first)
        if other.last is None:
            return _Part(self.first, self.middle, end)
        mid = self.middle.then(_Series.one(end)).then(other.middle)
        return _Part(self.first, mid, other.last)


_SEPARATOR = _Part(Group(), _EMPTY, Group())


@dataclass(frozen=True)
class _Text:
    first: int
    last: int
    body: _Part

    @classmethod
    def one(cls, before, letter, after):
        # Ordered phases D < token < U. A descent starts a new group.
        if letter == D and after != U:
            return cls(0, 0, _Part(Group(left=1)))
        if letter == U and before != D:
            return cls(2, 2, _Part(Group(right=1)))
        return cls(1, 1, _Part(Group(span=1, peak_slot=letter != J)))

    def then(self, other):
        part = self.body
        if self.last > other.first:
            part = part.then(_SEPARATOR)
        return _Text(self.first, other.last, part.then(other.body))

    def close(self):
        p = self.body
        if p.last is None:
            return _Series.one(p.first)
        if self.last > self.first:
            return _Series.one(p.first).then(p.middle).then(_Series.one(p.last))
        return _Series.one(p.last.then(p.first)).then(p.middle)


def groups(rank, trace):
    """Count (starting site, group) pairs with time labels kept fixed.

    rank denotes the lower even rank. The trace is the next even rank,
    promised to be a native cyclic motion profile with contact.
    """
    if type(rank) is not int or rank < 2 or rank % 2:
        raise ValueError("need a positive even lower rank")
    if not trace.length:
        raise ValueError("need a nonempty profile")
    nodes = list(_order(trace))
    first = {}
    for x in nodes:
        if x.length == 1 and x.last not in (D, U, J):
            raise ValueError("expected D, U, J")
        first[x] = x.last if x.length == 1 else first[x.left]
    root = trace, trace.last, first[trace]
    todo = [root]
    table = {}
    while todo:
        key = todo.pop()
        if key in table:
            continue
        x, before, after = key
        if x.length == 1:
            table[key] = _Text.one(before, x.last, after)
        else:
            a = x.left, before, first[x.right]
            b = x.right, x.left.last, after
            if a in table and b in table:
                table[key] = table[a].then(table[b])
            else:
                todo.extend((key, a, b))
    out = table[root].close()
    if out.delta or any(not g.span or g.span % 2 for _, g in out.groups):
        raise ValueError("unbalanced word or bad token parity")
    peak = max(b+g.left+g.peak_slot for b, g in out.groups)
    return Counter({(b+rank+1-peak, g): n for (b, g), n in out.groups.items()})


def choices(rank, b, g):
    """Return (proper crest or zero, empty permitted)."""
    if not (0 <= b <= rank-2 and 0 <= b+g.delta <= rank-2):
        return 0, False
    top = b+g.left
    empty = not g.peak_slot and top <= rank-1-(g.span > 2)
    proper = top-1 if g.left and g.right and 2 <= top <= rank else 0
    return proper, empty


def primitive(peak, slots, modulus):
    """Number of primitive leftward excursions, modulo modulus."""
    if peak == 0:
        return 0
    row = [int(i == 0) for i in range(peak)]
    power = [[int(abs(i-j) == 1) for i in range(peak)] for j in range(peak)]

    def multiply(left, right):
        cols = list(zip(*right))
        return [[sum(a*b for a, b in zip(u, v)) % modulus for v in cols]
                for u in left]

    for bit in reversed(bin(2*slots-2)[2:]):
        if bit == "1":
            row, = multiply([row], power)
        power = multiply(power, power)
    return row[0] % modulus


def count(rank, trace, modulus, empty_weight=1):
    """Local preceding-rank choices weighted per empty block, modulo modulus."""
    if type(modulus) is not int or modulus < 1:
        raise ValueError("need a positive modulus")
    total = 1
    for (b, group), times in groups(rank, trace).items():
        h, empty = choices(rank, b, group)
        slots = group.span//2
        value = primitive(h, slots, modulus)
        if empty:
            value += pow(empty_weight, slots, modulus)
        total = total*pow(value, times, modulus) % modulus
    return total

"""Learn a binary word from its first errors, using ranks on a tree of digits.

A leaf is a bit position, numbered from the least significant digit. A tree
can combine the digits in any order. Operations are over GF(2). See
time-tensor.md for the pivot rule and the packed counter.
"""

from dataclasses import dataclass
from functools import cache


def balanced(bits):
    """Build a balanced tree in a supplied order, most significant first by default."""
    if type(bits) is int:
        bits = tuple(reversed(range(bits)))
    if not bits:
        raise ValueError('need at least one time digit')
    if len(bits) == 1:
        return bits[0]
    m = len(bits)//2
    return balanced(bits[:m]), balanced(bits[m:])


def _nodes(t):
    if type(t) is tuple:
        left, right = t
        yield from _nodes(left)
        yield from _nodes(right)
    yield t


def _bits(value):
    """Positions of the set bits in a nonnegative vector."""
    while value:
        low = value & -value
        yield low.bit_length()-1
        value ^= low


def _outer(x, y, width):
    out = 0
    for i in _bits(x):
        out |= y << (width*i)
    return out


@dataclass(frozen=True, eq=False, slots=True)
class Word:
    """A leaf truth table or a sum of products on disjoint children."""
    tree: object
    terms: object

    def value(self, t):
        @cache
        def read(w):
            if type(w.tree) is int:
                return w.terms >> (t >> w.tree & 1) & 1
            return sum(read(l) & read(r) for l, r in w.terms) & 1
        return read(self)

    def parity(self):
        @cache
        def visit(w):
            if type(w.tree) is int:
                return w.terms.bit_count() & 1
            return sum(visit(l) & visit(r) for l, r in w.terms) & 1
        return visit(self)


class Digits:
    """Shared table of sums of products. No array indexed by elapsed time."""

    def __init__(self, tree):
        self.tree = tree
        self.nodes = tuple(_nodes(tree))
        self.leaves = tuple(t for t in self.nodes if type(t) is int)
        self.bits = len(self.leaves)
        if sorted(self.leaves) != list(range(self.bits)):
            raise ValueError('use every bit position once from zero')
        self.size = 1 << self.bits
        self._words = {}
        self._products = {}
        self._shifts = {}
        self.zero = self.cube(0, 1)
        self.one = self.cube(0, 0)
        self.initial = self.cube(self.size-1, 0)

    def word(self, tree, terms):
        key = tree, terms
        if key not in self._words:
            self._words[key] = Word(tree, terms)
        return self._words[key]

    def products(self, tree, pairs):
        terms = set()
        for x, y in pairs:
            if x.terms and y.terms:
                terms.symmetric_difference_update(((x, y),))
        return self.word(tree, frozenset(terms))

    def xor(self, *words):
        tree = words[0].tree
        if type(tree) is int:
            bits = 0
            for w in words:
                bits ^= w.terms
            return self.word(tree, bits)
        terms = set()
        for w in words:
            terms.symmetric_difference_update(w.terms)
        return self.word(tree, frozenset(terms))

    def mul(self, a, b):
        if not a.terms or a is b:
            return a
        if not b.terms:
            return b
        if type(a.tree) is int:
            return self.word(a.tree, a.terms & b.terms)
        if (a, b) not in self._products:
            self._products[a, b] = self.products(a.tree, (
                (self.mul(x, z), self.mul(y, w))
                for x, y in a.terms for z, w in b.terms))
        return self._products[a, b]

    def cube(self, mask, target):
        """Indicator of (time & mask) == target."""
        if target & ~mask:
            return self.word(self.tree, 0 if self.bits == 1 else frozenset())
        nodes = {}
        for t in self.nodes:
            if type(t) is int:
                x = 1 << (target >> t & 1) if mask >> t & 1 else 3
                nodes[t] = self.word(t, x)
            else:
                nodes[t] = self.products(t, [(nodes[t[0]], nodes[t[1]])])
        return nodes[self.tree]

    def prefix(self, length):
        """Indicator of time strictly below length."""
        if not 0 <= length <= self.size:
            raise ValueError('prefix outside the digit range')
        if length == self.size:
            return self.one
        masks = ((self.size-1) ^ ((1 << j)-1) for j in _bits(length))
        return self.xor(self.zero, *(self.cube(m, length & (m << 1)) for m in masks))

    def delay(self, word):
        """Zero at time zero and word(t-1) at each positive time."""
        if word in self._shifts:
            return self._shifts[word]

        @cache
        def part(w, j):
            t = w.tree
            if type(t) is int:
                if t > j:
                    return w
                # On times with lowest set bit j, decrement flips bits 0..j.
                return self.word(t, (w.terms & 1) << 1 if t == j else w.terms >> 1)
            return self.products(t, ((part(a, j), part(b, j)) for a, b in w.terms))

        shifted = self.xor(*(part(word, j) for j in self.leaves))
        self._shifts[word] = shifted
        return shifted


def _gather(vector, positions):
    return sum(((vector >> i) & 1) << j for j, i in enumerate(positions))


@dataclass
class _Sample:
    """Selected assignments on which evaluation is injective on the given span."""
    labels: tuple
    values: dict
    positions: tuple

    @classmethod
    def select(cls, labels, rows):
        # The grid order need not be chronological on interleaved digit sets.
        basis = {}
        for x in rows.values():
            while x:
                i = min(_bits(x), key=labels.__getitem__)
                if i not in basis:
                    basis[i] = x
                    break
                x ^= basis[i]
        chosen = tuple(sorted(basis, key=labels.__getitem__))
        return cls(tuple(labels[i] for i in chosen),
                   {w: _gather(x, chosen) for w, x in rows.items()}, chosen)


def _grid(a, b):
    return tuple(i | j for i in a.labels for j in b.labels)


def _inside(word, nodes):
    """Sample every subexpression using pairs of samples from the children."""
    groups = {t: set() for t in nodes}
    groups[word.tree].add(word)
    for t in reversed(nodes):
        if type(t) is tuple:
            for w in groups[t]:
                for a, b in w.terms:
                    groups[a.tree].add(a)
                    groups[b.tree].add(b)
    inside, tables = {}, {}
    for t in nodes:
        if type(t) is int:
            labels = (0, 1 << t)
            rows = {w: w.terms for w in groups[t]}
        else:
            left, right = (inside[u] for u in t)
            labels = _grid(left, right)
            rows = {}
            for w in groups[t]:
                x = 0
                for a, b in w.terms:
                    x ^= _outer(left.values[a], right.values[b], len(right.labels))
                rows[w] = x
        tables[t] = labels, rows
        inside[t] = _Sample.select(labels, rows)
    return inside, tables


def first(word):
    """Least time with value one, or None for a zero word."""
    inside, _ = _inside(word, tuple(_nodes(word.tree)))
    times = inside[word.tree].labels
    return times[0] if times else None


def _outside(word, nodes, inside):
    """Sample the coefficients of the subexpressions in their full context."""
    outside = {word.tree: _Sample((0,), {word: 1}, (0,))}
    for t in reversed(nodes):
        if type(t) is int:
            continue
        parent = outside[t]
        for k in (0, 1):
            sibling = inside[t[1-k]]
            labels = _grid(parent, sibling)
            rows = dict.fromkeys(inside[t[k]].values, 0)
            for w, x in parent.values.items():
                for pair in w.terms:
                    rows[pair[k]] ^= _outer(x, sibling.values[pair[1-k]], len(sibling.labels))
            outside[t[k]] = _Sample.select(labels, rows)
    return outside


@dataclass
class _Pivot:
    a: int
    b: int
    values: int
    samples: int
    prediction: Word


def _columns(table, outside):
    """Eliminate earliest entries of the unfolding at one tree node."""
    labels, rows = table
    cols = [0]*len(outside.labels)
    for w, x in outside.values.items():
        for j in _bits(x):
            cols[j] ^= rows[w]
    while any(cols):
        _, i, j = min((labels[i] | outside.labels[j], i, j)
                      for j, x in enumerate(cols) for i in _bits(x))
        values = cols[j]
        yield labels[i], outside.labels[j], values
        for k, x in enumerate(cols):
            if x >> i & 1:
                cols[k] ^= values


def predict(space, word, stop, *, ranks=None):
    """Preserve the prefix below stop. Set all later pivot coefficients to zero."""
    if not 0 <= stop <= space.size:
        raise ValueError('prefix outside the digit range')
    inside, tables = _inside(word, space.nodes)
    outside = _outside(word, space.nodes, inside)
    pivots = {}
    for t in space.nodes:
        labels, _ = tables[t]
        pivots[t] = basis = {}
        if type(t) is tuple:
            left, right = (pivots[u] for u in t)
            left_mask = sum(1 << i for i in _nodes(t[0]) if type(i) is int)
            width = len(inside[t[1]].labels)
        for a, b, values in _columns(tables[t], outside[t]):
            if a | b >= stop:
                break
            if type(t) is int:
                bits = sum(1 << i for i in _bits(values) if labels[i] | b < stop)
                result = space.word(t, bits)
            else:
                x, terms = values, []
                while x:
                    h = min(labels[i] for i in _bits(x))
                    if h | b >= stop:
                        break
                    u, v = left[h & left_mask], right[h & ~left_mask]
                    terms.append((u.prediction, v.prediction))
                    x ^= _outer(u.samples, v.samples, width)
                result = space.products(t, terms)
            basis[a] = _Pivot(a, b, values, _gather(values, inside[t].positions), result)
        if ranks is not None:
            ranks[t] = len(basis)
    return next((p.prediction for p in pivots[space.tree].values()), space.zero)


class Learner:
    """Supply the first mismatch with the target on each round."""

    def __init__(self, space):
        self.space = space
        self.word = space.zero
        self.mistakes = self.rank = self.stop = 0

    def correct(self, time):
        if not self.stop <= time < self.space.size:
            raise ValueError('time outside unverified suffix')
        self.stop = time+1
        self.mistakes += 1
        point = self.space.cube(self.space.size-1, time)
        ranks = {}
        self.word = predict(self.space, self.space.xor(self.word, point), self.stop, ranks=ranks)
        self.rank = max(self.rank, max(ranks.values()))


def _inverse_site(space, left, current, right):
    """One-hot outputs under the simultaneous inverse sweep."""
    add, mul = space.xor, space.mul
    empty = current[0]
    # At a positive pile, retain it if the right neighbor is positive,
    # then gain one if the left neighbor is empty.
    keep = add(space.one, right[0])
    base = [mul(right[0], add(space.one, empty))]
    base.extend(mul(keep, word) for word in current[1:])
    out = []
    for k, value in enumerate(base):
        plus = base[k-1] if k else space.zero
        positive = add(value, mul(left[0], add(value, plus)))
        # An empty pile receives all but one unit from its left neighbor.
        arrived = left[k+1] if k+1 < len(left) else space.zero
        if k == 0:
            arrived = add(arrived, left[0])
        out.append(add(positive, mul(empty, arrived)))
    return tuple(out)


def _bit_step(space, old, target, i, offsets):
    """Low-to-high check. A carry depends only on adjacent input/output bits."""
    add, mul, one, zero = space.xor, space.mul, space.one, space.zero
    active = one if i == 0 else old[i][-1]
    left = zero if i == 0 else one if i == 1 else old[i-1][-1]
    right = old[i+1][-1] if i+1 < len(old) else zero

    def plus(source, constant):
        carry = add(one, left)
        for j, y in enumerate(target):
            x = source[j] if source else zero
            c = constant >> j & 1
            yield add(x, carry, one if c else zero)
            # Recover the outgoing carry using this candidate output.
            if c:
                carry = add(one, y, mul(x, y))
            else:
                carry = mul(x, add(one, y))

    transfer = plus(old[i-1], offsets[i]-offsets[i-1]-1)
    retain = plus(old[i], 0)
    reset = plus(None, offsets[i])
    for a, b, c in zip(transfer, retain, reset):
        positive = add(c, mul(right, add(b, c)))
        yield add(a, mul(active, add(a, positive))) if i else positive


def packed(n, tree=None, *, binary=False, ledger=None):
    """Find the primitive period and both readouts without supplied histories."""
    from snaperz import catalan_number

    if type(n) is not int or n < 1:
        raise ValueError('positive n required')
    bound = catalan_number(n)
    space = Digits(balanced(bound.bit_length()) if tree is None else tree)
    if space.size <= bound:
        raise ValueError('include time through the Catalan bound')
    if n == 1:
        return {'period': 1, 'epsilon': 0, 'pulses': 1}
    high = 1 << (n-1).bit_length()
    offsets = (high-n,)+(high-1,)*(n-1)
    width = high.bit_length() if binary else n+1
    sites = [[Learner(space) for _ in range(width)] for _ in range(n)]
    for i, site in enumerate(sites):
        initial = n if i == 0 else 0
        code = initial+offsets[i] if binary else 1 << initial
        for k in _bits(code):
            site[k].correct(0)
    exterior = (space.one,)+(space.zero,)*n
    rounds = 0

    @cache
    def failure(w):
        return first(space.xor(w, space.initial) if w.value(0) else w)

    while True:
        rounds += 1
        words = [tuple(x.word for x in site) for site in sites]
        # Ignore the forced time-zero marker. Later ones stop the test.
        end = failure(words[0][-1])
        if binary:
            old = [tuple(space.delay(w) for w in row) for row in words]
        stop, failed = space.size, []
        for i, current in enumerate(words):
            if binary:
                expected = _bit_step(space, old, current, i, offsets)
            else:
                left = words[i-1] if i else exterior
                right = words[i+1] if i+1 < n else exterior
                expected = map(space.delay, _inverse_site(space, left, current, right))
            for k, output in enumerate(expected):
                t = failure(space.xor(output, current[k]))
                if t is None or t > stop:
                    continue
                if t < stop:
                    stop, failed = t, []
                failed.append((i, k))
        if end is not None and end < stop:
            epsilon = space.mul(words[-1][-1 if binary else 1], space.prefix(end)).parity()
            if ledger is not None:
                ledger.update(rounds=rounds, nodes=len(space._words),
                              mistakes=sum(x.mistakes for row in sites for x in row),
                              rank=max(x.rank for row in sites for x in row))
            return {'period': end, 'epsilon': epsilon, 'pulses': (1+epsilon)*end-n+1}
        assert 0 < stop <= bound
        if binary:
            # A failed carry check may be caused by a wrong lower output.
            # Use the verified predecessor to fix all bad bits at once.
            values = [sum(w.value(stop-1) << j for j, w in enumerate(row))-offsets[i]
                      for i, row in enumerate(words)]
            values = [0]+values+[0]
            corrections = []
            for i in {i for i, k in failed}:
                a, b, c = values[i:i+3]
                new = (int(not a) + (b if c else 0)) if b else max(a-1, 0)
                for k, w in enumerate(words[i]):
                    if w.value(stop) != ((offsets[i]+new) >> k & 1):
                        corrections.append((i, k))
            failed = corrections
        assert failed
        for i, k in failed:
            sites[i][k].correct(stop)

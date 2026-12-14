"""Choose an interval tree while learning first visit times of Catalan rows."""

from dataclasses import dataclass
from functools import cache
from itertools import product
from math import inf
from typing import NamedTuple


@dataclass(eq=False)
class Tree:
    i: int
    j: int
    labels: tuple
    rule: dict
    left: object = None
    right: object = None

    def trace(self, row):
        if self.left is None:
            return self.rule.get(row[self.i], (-1, 0))
        a, t = self.left.trace(row)
        b, u = self.right.trace(row)
        dest, w = self.rule.get((a, b), (-1, 0))
        return dest, t+u+w

    def time(self, row):
        dest, t = self.trace(row)
        return t if dest >= 0 else inf

    def width(self):
        w = len(self.labels)
        if self.left is None:
            return w
        return max(w, self.left.width(), self.right.width())

    def count(self, last=None):
        out = [0]*len(self.labels)
        if self.left is None:
            for a, (k, _) in self.rule.items():
                if last is None or a == last:
                    out[k] += 1
        else:
            left = self.left.count()
            right = self.right.count(last)
            for (a, b), (k, _) in self.rule.items():
                out[k] += left[a]*right[b]
        return out


def combine(oracle, limit, bound, i, j, left=None, right=None):
    if left is None:
        options = ((a, (a,)) for a in range(oracle.n+1))
    else:
        options = (((p, q), a+b) for p, a in enumerate(left.labels)
                   for q, b in enumerate(right.labels))
    visible = []
    for symbol, row in options:
        t = oracle.minimum(i, row)
        if t < limit:
            visible.append((t, symbol, row))
    basis = []
    rule = {}
    for t, symbol, row in sorted(visible):
        for k, (s, other) in enumerate(basis):
            if oracle.distance(i, row, t, other, s) >= limit-t:
                break
        else:
            k = len(basis)
            if k >= bound:
                return None
            basis.append((t, row))
            s = t
        rule[symbol] = k, t-s
    return Tree(i, j, tuple(a for _, a in basis), rule, left, right)


def predict(oracle, limit, bound):
    """Build a minimum-width visible tree, or None if the bound fails."""
    n = oracle.n
    tables = {}

    for i in range(n):
        tables[i, i+1] = combine(oracle, limit, bound, i, i+1)
        if tables[i, i+1] is None:
            return None
    for length in range(2, n+1):
        for i in range(n-length+1):
            j = i+length
            # The list of kept rows is independent of the split.
            splits = [(max(tables[i, k].width(), tables[k, j].width()), k)
                      for k in range(i+1, j) if (i, k) in tables and (k, j) in tables]
            if splits:
                _, k = min(splits)
                node = combine(oracle, limit, bound, i, j, tables[i, k], tables[k, j])
                if node is not None:
                    tables[i, j] = node
    return tables.get((0, n))


def retain(prices, x):
    """Keep the two cheapest distinct differences for each cost direction."""
    if x in prices:
        return
    prices.append(x)
    if len(x) == 1:
        prices[:] = [min(prices)]
        return
    if len(prices) < 3:
        return
    saved = set()
    for i in range(2):
        a = min(prices, key=lambda p: p[i])
        saved.add(a)
        b = min((p for p in prices if p[0]-p[1] != a[0]-a[1]),
                key=lambda p: p[i], default=None)
        if b is not None:
            saved.add(b)
    prices[:] = sorted(saved)


def gates(n, i, x, step, right_first=False):
    """Read x, returning possible incoming and outgoing gate messages and output."""
    if not step:
        yield 0, 0, x
        return
    if right_first:
        # Act on the right, then receive the left gate's transfer.
        if x == 1:
            outputs = ((-1-b, 1+b) for b in range(n+1))
        else:
            outputs = [(int(x > 0), max(0, x-1))]
        for right, a in outputs:
            yield -1-a, right, 0
            yield 0, right, a
            yield 1, right, a+1
        return
    if i:
        # The previous gate has pulled this whole site.
        yield -1-x, 0, 0
    for left in range(1+int(i > 0)):
        a = x+left
        if not a or i == n-1:
            yield left, 0, a
        elif a > 1:
            yield left, 1, a-1
        else:
            for b in range(n+1):
                yield left, -1-b, 1+b


class Oracle:
    """Minima and first mismatches of H and its update, with fixed subwords."""

    def __init__(self, tree, right_first=frozenset()):
        self.tree = tree
        self.n = n = tree.j
        self.root = (n,) + (0,)*(n-1)
        self.scale = (n+1)**n
        self.places = tuple((n+1)**(n-1-i) for i in range(n))
        self.first = {}

        # A signature carries the messages at the two ends of this interval,
        # the resulting tree label and whether the input matches the root.
        @cache
        def block(node, steps, fixed):
            out = {}

            def put(left, right, labels, flags, costs):
                if all(k < 0 and not flag for k, flag in zip(labels, flags)):
                    return
                key = right, labels, flags
                prices = out.setdefault(left, {}).setdefault(key, [])
                retain(prices, costs)

            if node.left is None:
                i = node.i
                rows = ((a,)*len(steps) for a in range(n+1)) if fixed == (None,) else fixed
                for xs in rows:
                    flags = tuple(step and a == self.root[i] for a, step in zip(xs, steps))
                    inputs = [gates(n, i, a, step, i in right_first) for a, step in zip(xs, steps)]
                    for records in product(*inputs):
                        left, right, ys = zip(*records)
                        labels, costs = zip(*(node.rule.get(y, (-1, 0)) for y in ys))
                        if len(steps) == 1:
                            costs = (costs[0]*self.scale + xs[0]*self.places[i],)
                        put(left, right, labels, flags, costs)
                return out
            cut = node.left.j-node.i
            ltab = block(node.left, steps, fixed[:cut])
            rtab = block(node.right, steps, fixed[cut:])
            for left, groups in ltab.items():
                for (mid, a, u), pa in groups.items():
                    for (right, b, v), pb in rtab.get(mid, {}).items():
                        labels, w = zip(*(node.rule.get(key, (-1, 0)) for key in zip(a, b)))
                        if len(steps) == 1:
                            w = (w[0]*self.scale,)
                        flags = tuple(x and y for x, y in zip(u, v))
                        for ca, cb in product(pa, pb):
                            put(left, right, labels, flags,
                                tuple(x+y+z for x, y, z in zip(ca, cb, w)))
            return out
        self.block = block

    def queries(self, steps, i, fixed):
        full = (None,)*i + fixed + (None,)*(self.n-i-len(fixed))
        data = self.block(self.tree, steps, full)
        for (_, labels, flags), pairs in data.get((0,)*len(steps), {}).items():
            for pair in pairs:
                if len(steps) == 1:
                    yield (self.n*self.places[0] if flags[0] else pair[0]+self.scale,)
                    continue
                yield tuple(0 if flag else inf if k < 0 else v+int(step)
                            for v, k, flag, step in zip(pair, labels, flags, steps))

    def error(self):
        return min((min(a, b) for a, b in self.queries((False, True), 0, ())
                    if a != b), default=inf)

    def minimum(self, i, row):
        key = i, row
        if key not in self.first:
            p = min((t for t, in self.queries((True,), i, tuple(zip(row)))), default=inf)
            if p == inf:
                self.first[key] = (inf, None)
            else:
                t, code = divmod(p, self.scale)
                self.first[key] = t, code-sum(x*self.places[i+j] for j, x in enumerate(row))
        return self.first[key][0]

    def distance(self, i, row, t, other, s):
        if self.first[i, row][1] != self.first[i, other][1]:
            return 0
        return min((min(a-t, b-s) for a, b in self.queries((True, True), i, tuple(zip(row, other)))
                    if a-t != b-s), default=inf)

    def clear(self):
        self.block.cache_clear()


class Result(NamedTuple):
    period: int
    visits: int
    epsilon: int
    pulses: int
    corrections: tuple
    diagram: Tree


def singleton(word, i=0):
    """Initial diagram containing just the packed start."""
    k = len(word)//2
    if k:
        return Tree(i, i+len(word), (word,), {(0, 0): (0, 0)},
                    singleton(word[:k], i), singleton(word[k:], i+k))
    return Tree(i, i+1, (word,), {word[0]: (0, 0)})


def packed(n):
    if n < 1:
        raise ValueError("positive width required")
    current = singleton((n,) + (0,)*(n-1))
    errors = [0]
    bound = 1
    while True:
        oracle = Oracle(current)
        t = oracle.error()
        if t == inf:
            oracle.clear()
            p, = current.count()
            hits, = current.count(1)
            eps = hits % 2 if n > 1 else 0
            return Result(p, hits, eps, (1+eps)*p-n+1, tuple(errors), current)
        errors.append(t)
        current = predict(oracle, t+1, bound)
        while current is None:
            bound *= 2
            current = predict(oracle, t+1, bound)
        oracle.clear()

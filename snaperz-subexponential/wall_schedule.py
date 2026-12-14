"""Compute all distinct active-pull returns on a packed lap in physical coordinates."""

from typing import NamedTuple

from arithmetic_return_family import inverse_sweep
from peak_gap_code import decode
from snaperz import sweep
from wall_stacks import Count


class Return(NamedTuple):
    entry: tuple
    end: tuple
    outside: int
    duration: int
    positive: bool       # Has a descendant at the head.


class Tree(NamedTuple):
    cut: int
    mass: int
    children: tuple


class Schedule:
    """A query is the physical prefix through an active pull, including its pile."""

    def __init__(self):
        self.returns = {}
        self.children = {}

    def arc(self, start):
        if start not in self.returns:
            self.returns[start] = self._arc(start)
        return self.returns[start]

    def _arc(self, start):
        if len(start) == 2:
            self.children[start] = ()
            return Return((start[1], 1), start, 2, sum(start), True)
        word = []
        z = sweep(start)
        elapsed = 1
        entry = None
        while True:
            before = sweep(z[:-2])[-1]
            if before == 1 and z[-2]:
                # The pull one cut lower empties the penultimate site.
                word.append(z[:-1])
                lower = self.arc(z[:-1])
                if z[-1]:
                    # The next lower entry immediately pulls this last pile.
                    z = inverse_sweep(lower.entry)+(z[-1],)
                    elapsed += lower.outside-1
                    break
                if sweep(lower.entry)[-1] < 2:
                    # Singleton run. The whole lower arc leaves the wall empty.
                    z = lower.end+(0,)
                    elapsed += lower.duration
                else:
                    # Old run. The spill starts one tick after the lower entry.
                    z = lower.entry+(0,)
                    elapsed += lower.outside
                continue
            if z[-1] and sweep(z[:-1])[-1] == 1:
                break
            z = sweep(z)
            elapsed += 1
            if z[-1] and entry is None:
                entry, outside = z, elapsed
        self.children[start] = tuple(word)
        positive = any(self.returns[child].positive for child in word)
        return Return(entry, z, outside, elapsed, positive)

    def count(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        if n == 1:
            return Count(1, 1, 0)
        first = decode((1,)*(n-1))+(1,)
        x = first
        period = visits = runs = 0
        while True:
            answer = self.arc(x)
            period += answer.duration
            visits += answer.duration-answer.outside+1
            runs += 1
            x = answer.end
            if x == first:
                return Count(period, visits, runs)

    def forest(self, n):
        """One rule per distinct ordered pull tree, with mass labels only."""
        self.count(n)
        if n == 1:
            return (), ()
        keys, ids = {}, {}

        def encode(x):
            if x not in ids:
                children = tuple(encode(y) for y in self.children[x])
                tree = Tree(len(x)-1, sum(x), children)
                ids[x] = keys.setdefault(tree, len(keys))
            return ids[x]

        roots = []
        first = decode((1,)*(n-1))+(1,)
        x = first
        while True:
            roots.append(encode(x))
            x = self.returns[x].end
            if x == first:
                return tuple(keys), tuple(roots)


class Clock(NamedTuple):
    outside: int
    extra: int


def clocks(trees):
    """Derive exterior durations without a single occupancy or marker address."""
    data = []
    for _, m, word in trees:
        reduced = bool(word and trees[word[-1]].mass < m)
        full = word[:-1] if reduced else word
        d = 2+sum(data[i].outside for i in full)+sum(data[i].extra for i in full[:-1])
        extra = data[word[-1]].outside-1 if reduced else 0
        data.append(Clock(d, extra))
    return tuple(data)


def replay(n, trees, roots):
    """Literal test decoder for a packed mass forest, one column per site."""
    if n == 1:
        return ((1,),)
    data = clocks(trees)
    before = list(range(n))
    flag = [False]+[not decode((1,)*h)[-1] for h in range(1, n)]
    columns = [[] for _ in range(n)]

    def visit(i):
        h, m, word = trees[i]
        a = m-before[h]
        first = trees[word[0]].mass-before[h-1] if word else 1
        for j in word:
            visit(j)
        d, extra = data[i]
        previous = flag[h]
        flag[h] = bool(extra)
        before[h] = trees[word[-1]].mass if extra else before[h-1]+1
        b = m-before[h]
        out = columns[h-1]
        if h == 1:
            out.append(1)
            out.extend(range(m, 1, -1))
        else:
            out.append(int(not previous))
            full = word[:-1] if extra else word
            if not full:
                # The initial transfers run until the remaining pile decreases.
                feeds = b+first-a-1
                out.extend(a+1-max(t-feeds, 0) for t in range(b))
            for k, j in enumerate(full):
                out.append(first if not k else 1)
                out.extend([0]*(data[j].outside-1))
                out.extend([1]*(data[j].extra if k+1 < len(full) else b))
            if extra:
                out.append(1 if full else first)
                out.extend([0]*(extra-1))
        if h == n-1:
            columns[h].extend([1]+[0]*(d-1)+[1]*(b+extra-1))

    for i in roots:
        visit(i)
    for j, col in enumerate(columns):
        k = min(j+1, n-1)
        columns[j] = tuple(col[k:]+col[:k])
    return tuple(columns)

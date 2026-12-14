"""Decode packed inverse histories from the nesting of empty runs.

A node has an ordered list of runs inside its own empty interval, and
at most one further run beginning on its first positive tick. Child
lists and the list of roots use binary concatenation grammars. The
decoder assumes a genuine packed forest. It accepts repeated laps too.
"""

from functools import cache
from typing import NamedTuple

from local_history_words import Words
from wall_schedule import Schedule
from wall_stacks import Count


class Branch(NamedTuple):
    inside: int  # grammar handle
    after: int   # child index, or -1


class Durations(NamedTuple):
    empty: int
    alone: int


class Starts(NamedTuple):
    first: int
    last: int
    pending: int   # last node, whose trailing overlap is still unknown
    complete: int  # grammar of earlier (node, overlap) records

    def shift(self, amount):
        return Starts(self.first+amount, self.last+amount,
                      self.pending, self.complete)


def arity_split(counts):
    """Recover the final-child flags from the unlabelled packed arities."""
    if not counts:
        raise ValueError("nonempty arity list required")
    flags = [counts[0]-1]
    for j in range(1, len(counts)):
        flags.append(flags[-1]+counts[j]-counts[-j])
    if (any(r not in (0, 1) or r > c for c, r in zip(counts, flags))
            or flags != flags[::-1]):
        raise ValueError("inconsistent arities")
    return flags


class EmptyForest:
    def __init__(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.n = n
        self.words = Words()
        self.branches, self.lengths = [], []
        self.index = {}
        self.roots = 0
        self.span = cache(self._span)
        self.starts = cache(self._starts)
        self.from_node = cache(self._from_node)

    def branch(self, inside, after=-1):
        key = Branch(inside, after)
        if key not in self.index:
            a = self.lengths[after].empty if after != -1 else 0
            k = 1
            if inside:
                last = self.words.at(inside, self.words.size[inside]-1)
                k += self.span(inside)-self.lengths[last].alone
            self.index[key] = len(self.branches)
            self.branches.append(key)
            self.lengths.append(Durations(k, a))
        return self.index[key]

    @classmethod
    def from_arities(cls, layers):
        """One explicit unlabelled child-count list per cut, head first."""
        table = cls(len(layers)+1)
        w = table.words
        lower = []
        for h, row in enumerate(layers, 1):
            if (not row or any(type(c) is not int or c < 0 for c in row)
                    or sum(row) != len(lower)):
                raise ValueError("inconsistent layer")
            flags = arity_split(row) if h > 1 else [0]*len(row)
            layer, i = [], 0
            for c, r in zip(row, flags):
                inside = w.build(lower[i:i+c-r])
                i += c
                layer.append(table.branch(inside, lower[i-1] if r else -1))
            lower = layer
        table.roots = w.build(lower)
        return table

    @classmethod
    def packed(cls, n):
        """Reference encoder via the physical forest. This can take a full lap."""
        table = cls(n)
        trees, roots = Schedule().forest(n)
        names = []
        for _, m, children in trees:
            reduced = children and trees[children[-1]].mass < m
            inside = children[:-1] if reduced else children
            names.append(table.branch(table.words.build(names[j] for j in inside),
                                      names[children[-1]] if reduced else -1))
        table.roots = table.words.build(names[j] for j in roots)
        return table

    def _span(self, word):
        if not word:
            return 0
        if self.words.children[word]:
            a, b = self.words.children[word]
            return self.span(a)+self.span(b)
        return sum(self.lengths[self.words.value[word]])+1

    def count(self):
        if self.n == 1:
            return Count(1, 1, 0)
        w = self.words

        @cache
        def visits(word):
            if w.children[word]:
                a, b = w.children[word]
                return visits(a)+visits(b)
            return self.lengths[w.value[word]].alone+1

        return Count(self.span(self.roots), visits(self.roots), w.size[self.roots])

    def _finish(self, left, next_start):
        b = next_start-left.last-sum(self.lengths[left.pending])
        if not 1 <= b <= self.n:
            raise ValueError("invalid overlap")
        w = self.words
        return w.join(left.complete, w.letter((left.pending, b)))

    def _join(self, left, right):
        if left is None or right is None:
            return left or right
        return Starts(left.first, right.last, right.pending,
                      self.words.join(self._finish(left, right.first), right.complete))

    def _starts(self, word, depth):
        if not word:
            return None
        if not self.words.children[word]:
            return self.from_node(self.words.value[word], depth)
        a, b = self.words.children[word]
        left, right = self.starts(a, depth), self.starts(b, depth)
        return self._join(left, right and right.shift(self.span(a)))

    def _from_node(self, i, depth):
        if depth == 0:
            return Starts(0, 0, i, 0)
        inside, after = self.branches[i]
        left = self.starts(inside, depth-1)
        right = self.from_node(after, depth-1) if after != -1 else None
        return self._join(left and left.shift(1),
                          right and right.shift(self.lengths[i].empty))

    def layer(self, h):
        """Grammar of (node, overlap length) from inverse time 1-h."""
        if not 1 <= h < self.n:
            raise ValueError("internal site required")
        x = self.starts(self.roots, self.n-1-h)
        if x is None or x.first != self.n-1-h:
            raise ValueError("invalid packed origin")
        return self._finish(x, x.first+self.span(self.roots))

    def supports(self, site):
        """Grammar for S + 2U + 4LS at this site, starting at inverse time zero."""
        if not 0 <= site < self.n:
            raise IndexError(site)
        w = self.words
        if self.n == 1:
            return w.letter(1)

        def join(*parts):
            result = 0
            for part in parts:
                result = w.join(result, part)
            return result

        @cache
        def repeat(c, length):
            result = 0
            block = w.letter(c)
            while length:
                if length % 2:
                    result = w.join(result, block)
                length //= 2
                if length:
                    block = w.join(block, block)
            return result

        @cache
        def child_events(word, final):
            if not word:
                return 0
            if w.children[word]:
                x, y = w.children[word]
                return w.join(child_events(x, False), child_events(y, final))
            k, a = self.lengths[w.value[word]]
            return join(repeat(0, k), w.letter(1+8*a), repeat(1, 0 if final else a))

        terminal = site == self.n-1

        @cache
        def emit(word):
            if w.children[word]:
                x, y = w.children[word]
                return w.join(emit(x), emit(y))
            i, b = w.value[word]
            k, a = self.lengths[i]
            if terminal:
                return join(repeat(0, k), w.letter(1+8*a), repeat(1, a+b-1))
            inside, after = self.branches[i]
            tag = self.lengths[after].alone if after != -1 else 0
            return join(w.letter(1), child_events(inside, True), repeat(2, a),
                        w.letter(3+8*tag), repeat(3, b-1))

        h = site if terminal else site+1
        data = emit(self.layer(h))
        p = self.span(self.roots)
        if w.size[data] != p:
            raise ValueError("incorrect layer length")
        data = w.join(w.slice(data, h-1, p), w.slice(data, 0, h-1))
        if not site:
            return data

        @cache
        def project(word, left):
            if not word:
                return 0
            if w.children[word]:
                x, y = w.children[word]
                return w.join(project(x, left), project(y, left))
            return w.letter(w.value[word] % 4 + 4*left)

        def finish(run):
            if not run:
                return 0
            a = w.at(run, 0)//8
            return w.join(project(w.slice(run, 0, a), 0),
                          project(w.slice(run, a, w.size[run]), 1))

        @cache
        def parts(word):
            # One unfinished positive prefix and suffix. No middle word
            # means the whole range is positive, stored as the prefix.
            if not w.children[word]:
                return (word, 0, 0) if w.value[word] % 2 else (0, word, 0)
            x, y = w.children[word]
            a, b, c = parts(x)
            d, e, f = parts(y)
            if not b:
                return w.join(a, d), e, f
            if not e:
                return a, b, w.join(c, d)
            return a, join(b, finish(w.join(c, d)), e), f

        pre, mid, suf = parts(data)
        if pre:
            raise ValueError("unexpected positive site at the packed root")
        return w.join(mid, finish(suf))

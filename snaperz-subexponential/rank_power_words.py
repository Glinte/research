"""Extract nested repetitions from compressed substrings without supplied periods."""

from functools import cache
from math import gcd, prod
from typing import NamedTuple

from local_history_words import Progression
from rank_power_box import box_point
from rank_relation import Relation


class Locations(NamedTuple):
    """start + sum(step*i for step, bound in axes), with 0 <= i <= bound."""

    start: int
    axes: tuple = ()

    def repeat(self, step, count):
        if count == 1:
            return self
        if self.axes:
            a, b = self.axes[-1]
            if a * (b + 1) == step:
                return Locations(self.start, self.axes[:-1] + ((a, (b + 1) * count - 1),))
        return Locations(self.start, self.axes + ((step, count - 1),))

    def last(self):
        return self.start + sum(a * b for a, b in self.axes)

    def contains(self, t):
        t -= self.start
        for a, b in reversed(self.axes):
            i, t = divmod(t, a)
            if not 0 <= i <= b:
                return False
        return t == 0


def common_tick(sets):
    """Do the supplied lists of locations share any position?"""
    sets = tuple(dict.fromkeys(sets))
    lo = max(x.start for x in sets)
    hi = min(x.last() for x in sets)
    if lo > hi:
        return False
    if all(x.contains(lo) for x in sets):
        return True
    if lo == hi:
        return False

    interval = Progression(lo, hi)
    longer = []
    for x in sets:
        if len(x.axes) == 1:
            interval = interval.intersect(Progression(x.start, x.last(), x.axes[0][0]))
            if interval is None:
                return False
        else:
            longer.append(x)
    if not longer:
        return True
    if interval.first == interval.last:
        return all(x.contains(interval.first) for x in longer)
    if (interval.step > 1 or lo > max(x.start for x in longer)
            or hi < min(x.last() for x in longer)):
        longer.append(Locations(interval.first, ((interval.step, interval.count_terms()-1),)))

    bounds = []
    congruences = []
    for x in longer:
        modulus = gcd(*(a for a, _ in x.axes))
        for start, old in congruences:
            if (start - x.start) % gcd(modulus, old):
                return False
        congruences.append((x.start, modulus))
        bounds.extend(b for _, b in x.axes)
    equations = []
    first, *rest = longer
    offset = len(first.axes)
    for x in rest:
        row = [0] * len(bounds)
        for i, (a, _) in enumerate(first.axes):
            row[i] = a
        for i, (a, _) in enumerate(x.axes, offset):
            row[i] = -a
        equations.append((row, x.start - first.start))
        offset += len(x.axes)
    return box_point(bounds, equations) is not None


def short_period(w, node):
    """Return the least period if at most half the length, else the length."""
    n = w.size[node]
    if n < 2:
        return n
    hits = w.near(w.slice(node, 0, (n + 1)//2), node, 1, n//2)
    if hits is not None:
        p = hits.first
        if w.equal(w.slice(node, 0, n-p), w.slice(node, p, n)):
            return p
    return n


def parse(w, word, depth, width):
    """Return disjoint (letter, Locations) terms or None if over budget."""
    if depth < 0 or width <= 0:
        raise ValueError("use nonnegative depth and positive width")

    @cache
    def trial(node, level):
        p = short_period(w, node)
        child = visit(w.slice(node, 0, p), level-1)
        if child is not None:
            return p, child
        return None

    @cache
    def visit(node, level):
        n = w.size[node]
        if n <= 3 * width:
            return node
        if not level:
            return None
        parts = []
        start = 0
        while start < n:
            if len(parts) == 3 * width:
                return None
            # Every length inside the remaining promised piece will work.
            # Larger accepted lengths need not form an interval.
            end = n
            best = trial(w.slice(node, start, n), level)
            if best is None:
                end, high = start + 1, n
                best = trial(w.slice(node, start, end), level)
                while end + 1 < high:
                    mid = (end + high)//2
                    attempt = trial(w.slice(node, start, mid), level)
                    if attempt is None:
                        high = mid
                    else:
                        end, best = mid, attempt
            parts.append((end-start, *best))
            start = end
        return tuple(parts)

    def emit(tree, start, size):
        if isinstance(tree, int):
            for i in range(size):
                yield w.at(tree, i), Locations(start+i)
            return
        for length, period, child in tree:
            used = min(length, size)
            count, tail = divmod(used, period)
            if count:
                for letter, loc in emit(child, start, period):
                    yield letter, loc.repeat(period, count)
            if tail:
                yield from emit(child, start + count*period, tail)
            start += used
            size -= used
            if not size:
                return

    result = visit(word, depth)
    trial.cache_clear()
    visit.cache_clear()
    return None if result is None else tuple(emit(result, 0, w.size[word]))


def check_terms(terms, allowed):
    """Decide any fixed-arity pointwise predicate on parsed words."""
    def visit(letters, locations):
        i = len(letters)
        if i == len(terms):
            return allowed(*letters) or not common_tick(locations)
        if i >= 2 and not common_tick(locations):
            return True
        return all(visit((*letters, letter), (*locations, group))
                   for letter, group in terms[i])

    return visit((), ())


class PowerRelation(Relation):
    """Use nested repetitions whenever the progression test is inconclusive."""

    def __init__(self, words, scale, allowed, depth=2, width=None):
        super().__init__(words, scale, allowed)
        self.depth = depth
        self.width = scale if width is None else width
        self.parsed = 0

    def arithmetic(self, *words):
        answer = super().arithmetic(*words)
        if answer is not None:
            return answer
        for i in (0, self.w.size[words[0]] - 1):
            if not self.allowed(*(self.w.at(x, i) for x in words)):
                return False
        expansions = []
        for word in words:
            terms = parse(self.w, word, self.depth, self.width)
            if terms is None:
                return None
            expansions.append(terms)
        if self.w.size[words[0]] <= min(4096, prod(map(len, expansions))):
            return all(self.allowed(*(self.w.at(x, i) for x in words))
                       for i in range(self.w.size[words[0]]))
        self.parsed += 1
        return check_terms(expansions, self.allowed)

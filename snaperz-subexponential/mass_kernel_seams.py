"""Fixed zero ranks during a circular binary lift, with no duration cutoff."""

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from math import gcd
import sys

from cyclic_fuss import parents, saturated
from fuss_sweep import inverse, sweep
from orbit_lift_returns import components


@dataclass(frozen=True)
class Block:
    word: str
    active: int
    leak: int
    period: int
    events: dict

    def at(self, g):
        """Positions of the zeros at saturation, or None without a hit."""
        key = 1 + (g-1) % self.period if self.period else g
        return self.events.get(key)


def fixed_blocks(word):
    """Direct check on one nonconstant binary string, in its given labelling."""
    if set(word) != {"0", "1"}:
        raise ValueError("use a nonconstant binary string")
    x = tuple(map(int, word))
    zeros = {j for j, a in enumerate(x) if not a}
    g = 1
    while not saturated(x, 2):
        x, = parents(x, 2)
        g += 1
        zeros = {j for j in zeros if not x[j]}
    if not zeros:
        return g, ()
    cuts = sorted(zeros)
    cuts.append(cuts[0]+len(word))
    return g, tuple((word+word)[a:b] for a, b in zip(cuts, cuts[1:]))


def block(word):
    """Finite inverse orbit. The binary input is at time 1."""
    if len(word) < 2 or word[0] != "0" or set(word) - {"0", "1"}:
        raise ValueError("use a binary word of length at least two starting at zero")
    root = tuple(2*i-int(b) for i, b in enumerate(word))
    x, g = root, 1
    untouched = {j for j in range(1, len(word)) if word[j] == "0"}
    active = 0 if untouched else 1
    events = {}
    while True:
        x = inverse(x, 2)
        g += 1
        if x[-1] == 2*(len(x)-1):
            return Block(word, active, g, 0, events)
        if x == root:
            return Block(word, active, 0, g-1, events)
        if untouched:
            untouched = {j for j in untouched if x[j] == 2*j}
            if not untouched:
                active = g
        if all(a == 2*j or a == x[j-1] for j, a in enumerate(x)):
            events[g] = "".join("01"[a == 2*j] for j, a in enumerate(x))


def blocks(k):
    """Reference generator for small cut spacings."""
    for r in range(2, k+1):
        for bits in product("01", repeat=r-1):
            yield block("0"+"".join(bits))


def read_blocks(lines):
    """Read the faster finite orbit enumeration from mass_kernel_seams.cpp."""
    k = int(next(lines))
    seen = set()
    for row in lines:
        word, active, leak, period, *events = row.split()
        if word in seen or not 2 <= len(word) <= k or word[0] != "0":
            raise ValueError("invalid block list")
        seen.add(word)
        hits = {int(g): y for g, y in zip(events[::2], events[1::2], strict=True)}
        yield Block(word, int(active), int(leak), int(period), hits)
    if len(seen) != (1 << k)-2:
        raise ValueError("incomplete block list")


def dictionaries(records):
    """Irreducible blocks for each possible nonperiodic lift duration."""
    words = {}
    transient = defaultdict(set)
    periodic = []
    for b in records:
        if not b.active:
            continue
        words[b.word] = b
        if b.period:
            periodic.append(b)
        else:
            for g in b.events:
                if g >= b.active:
                    transient[g].add(b.word)
    for g, names in transient.items():
        names.update(b.word for b in periodic if b.active <= g and b.at(g))
    return words, dict(transient)


def openings(info):
    """First positive times after one step at internal 0-to-1 changes."""
    @lru_cache(None)
    def time(u):
        x = tuple(2*j-int(b) for j, b in enumerate(u))
        t = 1
        while True:
            x = sweep(x, 2)
            t += 1
            if x[-1] == 2*(len(u)-1):
                return t

    return {time(w[:j]) for w, b in info.items() if b.period
            for j in range(1, len(w)) if w[j-1:j+1] == "01"}


def _dyadic(d):
    return d > 0 and not d & (d-1)


def _possible(names, g, info):
    """Necessary for a product of dyadic period greater than the block bound."""
    if len(names) <= 1 or not _dyadic(gcd(*map(len, names))):
        return False
    leaking = [info[w] for w in names if info[w].leak]
    if not leaking:
        return False
    return not any(t < g and all(info[w].at(t) for w in names)
                   for t in leaking[0].events)


def _opposite(w):
    return w.translate(str.maketrans("01", "10"))


def _difference(w):
    return "".join("01"[a != b] for a, b in zip(w, w[1:]+"0"))


def _codes(names, g, info, side, siblings):
    out = {}
    for w in names:
        if siblings:
            code = _opposite(w) if side else w
        elif side:
            code = _difference(w)
        else:
            code = info[w].at(g)[1:] + "1"
        if code in out:
            raise AssertionError("block coding must be injective")
        out[code] = w
    return out


def overlap(a, b):
    """Residual suffix graph. Each edge reads one whole block on one side."""
    start = ("", 0)
    graph = {start: [((w, 0), (0, 0, name)) for w, name in a.items()]}
    for side, source, other in ((0, a, b), (1, b, a)):
        for w in source:
            for i in range(len(w)):
                u = w[i:]
                if (u, side) in graph:
                    continue
                edges = graph[u, side] = []
                for v, name in other.items():
                    if u == v:
                        target = start
                    elif u.startswith(v):
                        target = (u[len(v):], side)
                    elif v.startswith(u):
                        target = (v[len(u):], 1-side)
                    else:
                        continue
                    edges.append((target, (1-side, min(len(u), len(v)), name)))
    return graph


def _summaries(graph):
    """Weighted cyclic period and all block names lying on internal edges."""
    for comp in components(graph):
        queue = [next(iter(comp))]
        depths = {queue[0]: 0}
        names = set(), set()
        period = count = 0
        for x in queue:
            for y, (side, length, name) in graph[x]:
                if y not in comp:
                    continue
                names[side].add(name)
                count += 1
                d = depths[x]+length
                if y in depths:
                    period = gcd(period, d-depths[y])
                else:
                    depths[y] = d
                    queue.append(y)
        yield period, count == len(comp), names


@dataclass(frozen=True, order=True)
class Link:
    g: int
    h: int
    period: int
    left: tuple
    right: tuple


def links(info, left, right, *, siblings, minimum=32):
    """Necessary conditions on sibling or successive lifts, both periods >= minimum."""
    if minimum <= max(map(len, info), default=0):
        raise ValueError("the period threshold must exceed the block bound")

    def prepare(side, rows):
        return {g: _codes(names, g, info, side, siblings) for g, names in rows.items()
                if _possible(names, g, info)}

    a = prepare(0, left)
    b = prepare(1, right)
    for g, u in a.items():
        for h, v in b.items():
            if siblings and left is right and h > g:
                continue
            for d, simple, (p, q) in _summaries(overlap(u, v)):
                if not _dyadic(d) or (simple and d < minimum):
                    continue
                if _possible(p, g, info) and _possible(q, h, info):
                    yield Link(g, h, d, tuple(sorted(p)), tuple(sorted(q)))


def certificate(info, words):
    """Try both signs, two successive lifts and a further lift after a fork."""
    forks = sorted(links(info, words, words, siblings=True))
    pairs = sorted(links(info, words, words, siblings=False))
    after = []
    for x in forks:
        for g, names in ((x.g, x.left), (x.h, x.right)):
            after.extend(links(info, {g: names}, words, siblings=False))
    return forks, pairs, sorted(after)


if __name__ == "__main__":
    info, words = dictionaries(read_blocks(sys.stdin))
    print("Durations", len(words), "maximum", max(words, default=0))
    print("Opening times", len(openings(info)))
    for title, tests in zip(("Siblings", "Successive", "After siblings"),
                            certificate(info, words)):
        print(title, len(tests))
        for x in tests:
            print(x.g, x.h, x.period, *x.left, "/", *x.right)

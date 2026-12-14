"""Fixed zero ranks during a circular binary lift, with no duration cutoff."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import product

from cyclic_fuss import parents, saturated
from fuss_sweep import inverse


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

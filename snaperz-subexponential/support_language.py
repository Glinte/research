"""An all-width alphabet bound for adjacent support histories.

See support-alphabet.md. Support pairs have integer labels S+2U.
The table contains a superset of the physical factor language.
"""

from functools import cache
from itertools import product

BLOCK = 43


def strip():
    """Clip six consecutive inverse sites at 6,5,4,3,2,1 respectively."""
    rows = list(product(*(range(cap+1) for cap in range(6, 0, -1))))
    index = {x: j for j, x in enumerate(rows)}
    for x in rows:
        center = tuple(min(6-i, 1-int(bool(x[i-1])) + x[i]*int(bool(x[i+1])))
                       if x[i] else max(x[i-1]-1, 0) for i in range(1, 5))
        if x[0]:
            base = x[0]*int(bool(x[1]))
            left = {base, min(base+1, 6)}
        else:
            left = range(7)
        if x[5]:
            right = (0, 1) if x[4] else (1,)
        else:
            right = (int(x[4] > 1),)
        yield (int(x[3] > 0) + 2*int(x[4] > 0),
               tuple(index[(a, *center, b)] for a in left for b in right))


@cache
def automaton():
    """Use reachable sets of rows, including the universal starting set."""
    graph = list(strip())
    sets = [frozenset(range(len(graph)))]
    ids = {sets[0]: 0}
    transitions = []
    for group in sets:
        reach = [set() for _ in range(4)]
        for j in group:
            code, ends = graph[j]
            reach[code].update(ends)
        row = []
        for symbol, ends in enumerate(reach):
            if ends:
                target = frozenset(ends)
                if target not in ids:
                    ids[target] = len(sets)
                    sets.append(target)
                row.append((symbol, ids[target]))
        transitions.append(tuple(row))
    return tuple(transitions)


@cache
def counts(k):
    """Number of distinct readable length-k words from each state."""
    if k < 0:
        raise ValueError("negative word length")
    graph = automaton()
    if not k:
        return (1,)*len(graph)
    shorter = counts(k-1)
    return tuple(sum(shorter[v] for _, v in edges) for edges in graph)


def rank(block):
    """Zero-based lexicographic rank among readable blocks of equal length."""
    state = code = 0
    for j, x in enumerate(block):
        sizes = counts(len(block)-j-1)
        for letter, v in automaton()[state]:
            if letter == x:
                state = v
                break
            code += sizes[v]
        else:
            raise ValueError("outside the strip language")
    return code


def unrank(code, size=BLOCK):
    if not 0 <= code < counts(size)[0]:
        raise ValueError("rank outside the strip language")
    block = []
    state = 0
    for j in range(size):
        sizes = counts(size-j-1)
        for letter, v in automaton()[state]:
            if code < sizes[v]:
                state = v
                block.append(letter)
                break
            code -= sizes[v]
    return tuple(block)


def blocks(length):
    """Absorb a short tail into the last block of at least BLOCK ticks."""
    for start in range(0, length-BLOCK+1, BLOCK):
        size = length-start
        yield start, BLOCK if size >= 2*BLOCK else size


def encode(pairs):
    """One bit per tick for lengths >= BLOCK. Short words use raw pairs."""
    if len(pairs) < BLOCK:
        return tuple(bit for x in pairs for bit in (x & 1, x >> 1))
    bits = []
    for j, size in blocks(len(pairs)):
        code = rank(pairs[j:j+size])
        bits.extend((code >> shift) & 1 for shift in range(size))
    return tuple(bits)


def decode(bits, length):
    if length < 0 or len(bits) != (2*length if length < BLOCK else length):
        raise ValueError("wrong length for pair tape")
    if length < BLOCK:
        return tuple(a+2*b for a, b in zip(bits[::2], bits[1::2]))
    pairs = []
    for j, size in blocks(length):
        code = sum(bits[j+k] << k for k in range(size))
        pairs.extend(unrank(code, size))
    return tuple(pairs)


def mark_bits(records):
    """Encode the untimed (b, multiple discharge) records of one site."""
    result = []
    for b, flag in records:
        if b < 1 or flag not in (0, 1):
            raise ValueError("invalid run record")
        result.extend([0]*(b-1))
        result.extend((1, flag))
    return tuple(result)


def read_marks(bits):
    b = 1
    marker = False
    for x in bits:
        if marker:
            yield b, x
            b = 1
            marker = False
        elif x:
            marker = True
        else:
            b += 1
    if marker or b != 1:
        raise ValueError("incomplete record")

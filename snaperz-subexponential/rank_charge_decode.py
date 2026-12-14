"""Decode a compressed seven-cut charge word using local possible states."""

from dataclasses import dataclass
from functools import cache

from local_history_words import Words

Vector = tuple[int, ...]


def admissible(n: int, m: Vector, y: Vector) -> bool:
    """Check pile nonnegativity, support and the collision suffix rule."""
    if any(not 0 <= a <= b <= n for a, b in zip(y, m, strict=True)):
        return False
    for i in range(6):
        pile = m[i + 1] - m[i] + y[i] - y[i + 1]
        if pile < 0 or bool(pile) != bool(y[i]):
            return False
        if i and y[i - 1] and y[i] and y[i + 1] != y[i] - 1:
            return False
    return True


def successors(n: int, m: Vector, y: Vector, charge: Vector, after: Vector):
    """The driver may choose only the next count at the leftmost cut."""
    suffix = []
    for i in range(1, 7):
        if y[i]:
            if charge[i]:
                return
            value = y[i] - bool(y[i - 1])
        else:
            amount = m[i] - m[i - 1] + y[i - 1] - bool(y[i - 1])
            value = amount + charge[i]
            if value < 0 or bool(value) != bool(amount):
                return
        suffix.append(value)
    if y[0]:
        if charge[0]:
            return
        first = (y[0], y[0] - 1) if y[1] == y[0] - 1 else (y[0],)
    else:
        # A nonzero charge requires a positive transfer and positive count.
        low = max(1, 1 + charge[0]) if charge[0] else 0
        first = range(low, min(after[0], n + charge[0]) + 1)
    for value in first:
        candidate = (value, *suffix)
        if admissible(n, after, candidate):
            yield candidate


@dataclass(frozen=True)
class Decoded:
    """Mass grammar after each transition and the possible final counts."""

    output: int
    ends: frozenset[Vector]
    entries: int


def decode(n: int, words: Words, root: int, masses: Vector, counts: Vector) -> Decoded:
    """Convert valid input to rightmost prefix masses in the same AVL grammar.

    A successful local path alone does not certify a full packed trajectory.
    """
    if len(masses) != 7 or len(counts) != 7 or not admissible(n, masses, counts):
        raise ValueError("invalid initial seven-cut state")

    @cache
    def visit(node, m, y):
        if not node:
            return m, 0, frozenset([y])
        if not words.children[node]:
            u = words.value[node]
            after = tuple(a + b for a, b in zip(m, u, strict=True))
            ends = frozenset(successors(n, m, y, u, after))
            output = words.letter(after[6] - next(iter(ends))[6]) if ends else 0
            return after, output, ends

        left, right = words.children[node]
        mid, head, candidates = visit(left, m, y)
        if not candidates:
            return None, 0, frozenset()
        ends = set()
        output = 0
        final = None
        for z in candidates:
            after, tail, found = visit(right, mid, z)
            if found:
                final = after
                joined = words.join(head, tail)
                if output and joined != output:
                    raise AssertionError(
                        "paths with the same input gave different outputs"
                    )
                output = joined
                ends.update(found)
        return final, output, frozenset(ends)

    _, output, ends = visit(root, masses, counts)
    if not ends:
        raise ValueError("no compatible local path")
    return Decoded(output, ends, visit.cache_info().currsize)

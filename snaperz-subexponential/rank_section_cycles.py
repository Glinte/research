"""Count independent cycles of two-sided section contexts across widths."""

from collections import Counter, defaultdict

from rank_section_filters_tests import packed
from rank_section_restarts import sections


def component(parent, vertex):
    while vertex in parent:
        vertex = parent[vertex]
    return vertex


def packed_word(n):
    return tuple(c for _, c, _ in sections(packed(n)))


def fresh_cycles(words):
    """Yield (width, extended factor) when the edge closes a cycle.

    Each packed lap has its own unique maximum letter. Thus the sorted
    rotations of the pooled words are all distinct as infinite sequences.
    """
    starts = [(m, j) for m in sorted(words) for j in range(len(words[m]))]
    prefixes = [() for _ in starts]
    while len(set(prefixes)) < len(starts):
        forests = defaultdict(dict)
        seen = set()
        for i, (m, j) in enumerate(starts):
            z = prefixes[i]
            w = words[m]
            a, b = w[j - 1], w[(j + len(z)) % len(w)]
            prefixes[i] = z + (b,)
            edge = (a, z, b)
            if edge in seen:
                continue
            seen.add(edge)
            parent = forests[z]
            u, v = component(parent, (0, a)), component(parent, (1, b))
            if u == v:
                yield m, (a,) + z + (b,)
            else:
                parent[u] = v


if __name__ == "__main__":
    words = {m: packed_word(m) for m in range(17, 42)}
    counts = Counter(m for m, _ in fresh_cycles(words))
    for m, w in words.items():
        print(m, len(w), counts[m])

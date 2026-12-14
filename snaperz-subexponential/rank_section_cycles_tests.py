"""Two-sided cycles and visible locations in the original excess word."""

from collections import Counter, defaultdict

from rank_section_cycles import fresh_cycles, packed_word
from rank_section_filters import annotate, maxima, templates
from rank_section_restarts import horizons


def factors(w, k):
    ww = w * (2 + k // len(w))
    return {ww[i : i + k] for i in range(len(w))}


def cycle_rank(words, k):
    """Independent calculation from simultaneous graphs."""
    graphs = defaultdict(set)
    for w in words:
        for x in factors(w, k + 2):
            graphs[x[1:-1]].add((x[0], x[-1]))
    total = 0
    for edges in graphs.values():
        vertices = {(i, x[i]) for x in edges for i in (0, 1)}
        total += len(edges) - len(vertices)
        while vertices:
            total += 1
            todo = [vertices.pop()]
            while todo:
                i, value = todo.pop()
                for x in edges:
                    y = (1 - i, x[1 - i])
                    if x[i] == value and y in vertices:
                        todo.append(y)
                        vertices.remove(y)
    return total


def test_pooled():
    words = {m: packed_word(m) for m in range(17, 32)}
    cycles = list(fresh_cycles(words))
    assert len(cycles) == 129
    depths = Counter(len(x) - 2 for _, x in cycles)
    for k in range(max(depths) + 2):
        assert depths[k] == cycle_rank(words.values(), k)
    for m, x in cycles:
        assert max(x) < m - 16
        assert x in factors(words[m], len(x))
        assert not any(x in factors(w, len(x)) for i, w in words.items() if i < m)


def test_filtered_witnesses():
    words = {m: packed_word(m) for m in (32, 41)}
    w = words[41]
    patterns = templates(w, horizons(41))
    d = max(patterns)
    middle = w[1 + d : len(w) - d]
    letters = annotate(middle, patterns)
    keep = maxima(letters)
    cuts = {1 + d, len(w) - d}
    for j in keep:
        p = j + d + 1
        cuts.update((p, p + 1, p + letters[j][1] + 1))
    for m, x in fresh_cycles(words):
        if m == 41:
            for j in range(len(w)):
                if w[j : j + len(x)] == x:
                    assert any(j < p < j + len(x) for p in cuts)

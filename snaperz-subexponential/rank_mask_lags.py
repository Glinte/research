"""Literal lag tests for binary words. See rank-mask-lags.md."""

from collections import Counter, defaultdict
from itertools import product


def windows(word, length):
    extended = word * (2 + length // len(word))
    return [tuple(extended[t : t + length + 1]) for t in range(len(word))]


def rectangles(x, y, labels, k):
    """Count complete four-corner graphs at each pair of prefix lengths."""
    a, b = windows(x, k), windows(y, k)
    result = Counter()
    for i, j in product(range(k), repeat=2):
        graphs = defaultdict(int)
        for u, v, label in zip(a, b, labels, strict=True):
            graphs[label, u[:i], v[:j]] |= 1 << (u[i] + 2 * v[j])
        result[i, j] = sum(code == 15 for code in graphs.values())
    return +result


def heights(counts):
    """Signed lag. A positive d means x branches later."""
    result = Counter()
    for i, j in counts:
        d = i - j
        result[d] = max(result[d], 1 + min(i, j))
    return result


def weight(h):
    value = 1
    a = 1
    while a <= max(map(abs, h), default=0):
        for sign in (-1, 1):
            value = max(value, sum(min(h[sign * d], a) for d in range(a, 2 * a)) / a)
        a *= 2
    return value


def splits(word, starts):
    """Partition bitsets of starts, emitting only actual binary branches."""
    p = len(word)
    bits = sum(1 << i for i, x in enumerate(word) if x)
    groups = [starts]
    for i in range(p):
        if not groups:
            break
        following = []
        for g in groups:
            a, b = g & bits, g & ~bits
            if a and b:
                yield i, a, b
            for child in (a, b):
                if child.bit_count() > 1:
                    following.append(child)
        groups = following
        bits = (bits >> 1) | ((bits & 1) << (p - 1))


def full_counts(x, y, labels):
    """Full period test with fewer than P² pairs of binary branches."""
    by_label = defaultdict(int)
    for i, label in enumerate(labels):
        by_label[label] |= 1 << i
    counts = Counter()
    for starts in by_label.values():
        right = list(splits(y, starts))
        for i, a, b in splits(x, starts):
            for j, c, d in right:
                if a & c and a & d and b & c and b & d:
                    counts[i, j] += 1
    return counts

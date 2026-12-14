"""Compressed local Snaperz transfers encoding disjointness. See support-strip.md."""

from functools import cache

from level_history import Check


def subset_words(w, weights, target):
    """Two binary ropes intersect exactly when the subset sum is attainable."""
    width = max(sum(weights), target)+1
    zero = w.letter(0)

    @cache
    def zeros(length):
        if not length:
            return 0
        if length == 1:
            return zero
        return w.join(zeros(length//2), zeros(length-length//2))

    a = w.letter(1)
    b = w.join(zeros(target), w.join(a, zeros(width-target-1)))
    total = 0
    for weight in weights:
        a = w.join(a, w.join(zeros(width+weight-1-total), a))
        b = w.join(b, b)
        total += weight
    return w.join(a, zeros(width-1-total)), b


def birth(x):
    return {'*': 16, 0: 2, 1: 8}[x]


def final(x):
    return 8 if x == 0 else 2


def left_profiles(prev, x, nxt):
    """D0 and D1. The left input controls the center's leading absence."""
    h = birth(x)
    a = 1 if x == 1 else 7
    gap = [1, 0, h+1] if '*' in (prev, x) else [h+1]
    level = 1 if '*' in (x, nxt) else birth(nxt)+1
    left = gap + [0]*a + [level]*h
    d1 = [16]*len(gap) + [16-h]*a + list(range(16-h, 16))
    return [1+d-y for d, y in zip(d1, left)], d1


def right_profiles(prev, x, nxt):
    """D2 and D3. The right input controls the center's discharges."""
    gap = [final(prev)]
    if '*' in (prev, x):
        gap.extend([1, 2])
    if x == 0:
        active = [1]*8 + [0]
        partial = list(range(9))
    else:
        f = 16 if x == '*' else 2
        active = [1, 1, 0, f+1, 0] + [1]*(f+1) + [0]
        partial = [0, 1, 2, 1-f, 2-f] + list(range(1-f, 3))
    d2 = [15]*len(gap) + [15+y for y in partial]
    return d2, [d-1+y for d, y in zip(d2, gap+active)]


def strip(w, a, b):
    """Four ropes of normalized cut surpluses. Only the center may fail."""
    if w.size[a] != w.size[b]:
        raise ValueError('input lengths differ')
    scan = Check(w)

    @cache
    def reverse(x):
        if not w.children[x]:
            return x
        left, right = w.children[x]
        return w.join(reverse(right), reverse(left))

    def encode(word, profiles):
        pad = w.build('**')
        x = w.join(w.join(pad, word), w.join(reverse(word), pad))
        pairs = scan.image(x, lambda p, q: (p, q), pairs=True)
        triples = scan.image(pairs, lambda p, q: (*p, q[1]), pairs=True)

        @cache
        def emit(node):
            if not w.children[node]:
                return tuple(w.build(t) for t in profiles(*w.value[node]))
            left, right = w.children[node]
            return tuple(w.join(u, v) for u, v in zip(emit(left), emit(right)))

        return emit(triples)

    return *encode(a, left_profiles), *encode(b, right_profiles)

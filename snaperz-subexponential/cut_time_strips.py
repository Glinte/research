"""Finite interval graph for a band of eleven successive even ranks."""

from collections import Counter

from cut_time_depth import components, graphs, trim


PATTERNS = ("JJUD", "JJDUDU", "JJUUDD", "JJDUUUDDDU", "JJUDJJDUUDDU")


def certificate():
    sizes = []
    for g in graphs(finite=True):
        sizes.append((len(g), sum(map(len, g.values()))))
    parts = list(components(g))
    for c in parts:
        signs = {a for u in c for a, v in g[u] if v in c and a in "DE"}
        if len(signs) > 1:
            raise ValueError("the base position can turn in a component")
    flat = trim({u: {(a, v) for a, v in edges if a not in "DE"}
                 for u, edges in g.items()})
    loops = Counter()
    for c in components(flat):
        if any(len(flat[u]) != 1 for u in c):
            raise ValueError("the flat component need not be a simple cycle")
        source = u = next(iter(c))
        period = ""
        while True:
            (a, u), = flat[u]
            period += a
            if u == source:
                break
        loops[min(period[i:]+period[:i] for i in range(len(period)))] += 1
    return sizes, len(parts), loops


def split(words):
    """Minimum pieces of the two kinds on an explicit eleven-rank trace.

    The output uses half-open time intervals. The third field is the
    index of a J-free rank, or the matching periodic word in phase.
    """
    if len(words) != 11 or any(len(w) != len(words[0]) for w in words):
        raise ValueError("need eleven words of the same length")
    if any(set(w) - set("DUJ") for w in words):
        raise ValueError("unknown motion letter")
    rotations = {s[i:]+s[:i] for s in PATTERNS for i in range(len(s))}
    start = 0
    while start < len(words[0]):
        ordinary = set(range(11))
        periodic = rotations
        end = start
        while end < len(words[0]):
            free = {j for j in ordinary if words[j][end] != "J"}
            matches = {s for s in periodic if words[-1][end] == s[(end-start) % len(s)]}
            if not free and not matches:
                break
            ordinary, periodic = free, matches
            end += 1
        yield start, end, min(ordinary) if ordinary else min(periodic)
        start = end


if __name__ == "__main__":
    print(certificate())

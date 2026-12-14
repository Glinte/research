"""Count distinct lists of following particles per packed opening key."""

import argparse
from collections import defaultdict
import re

from local_history import inverse, messages


def packed_words(n, cap):
    """Inverse-time W letters, with the packed root once at the start."""
    if not 2 <= n <= 127 or cap < 1:
        raise ValueError("use 2 <= width <= 127 and positive lap cap")
    data = bytearray()
    root = x = (n,) + (0,)*(n-1)
    for _ in range(cap):
        data.extend(messages(x))
        x = inverse(x)
        if x == root:
            return data
    raise ValueError("cap reached before a full lap")


def openings(data, n, radius, modulus):
    """Group long openings by site, prefix mass, exterior letters and phase."""
    if radius < 1 or modulus < 1:
        raise ValueError("radius and phase modulus must be positive")
    groups = defaultdict(list)
    if radius >= len(data)//n:
        return groups
    pattern = re.compile(rb"\x01{%d,}" % (radius+1))
    for i in range(1, n):
        word = bytes(data[i-1::n])
        context = word[-radius:] + word
        for match in pattern.finditer(word):
            t = match.start()
            x = [code//2 for code in data[t*n:(t+1)*n]]
            key = i, sum(x[:i]), context[t:t+radius], t % modulus
            groups[key].append(tuple(j for j in range(i, n) for _ in range(x[j])))
    return groups


def summary(groups, depth):
    if depth < 2:
        raise ValueError("depth must be at least two")
    sizes = [len({row[:depth-1] for row in group}) for group in groups.values()]
    return sum(sizes), sum(size > 1 for size in sizes), max([1] + sizes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", type=int)
    parser.add_argument("cap", type=int)
    parser.add_argument("modulus", type=int)
    parser.add_argument("radius", type=int, nargs="+")
    args = parser.parse_args()
    n = args.width
    data = packed_words(n, args.cap)
    print("period", len(data)//n)
    print("radius sources keys depth lists ambiguous maximum")
    for radius in args.radius:
        groups = openings(data, n, radius, args.modulus)
        total = sum(map(len, groups.values()))
        for depth in sorted({n} | {d for d in (4, 8, 16, 32) if d < n}):
            print(radius, total, len(groups), depth, *summary(groups, depth))


if __name__ == "__main__":
    main()

"""Read the two first-hit marks from unlabelled drops on nearby cuts."""

import argparse
from collections import Counter

from local_history import inverse
from rank_wait_positive import reference
from snaperz import states


def columns(x):
    first = x
    rows = []
    while True:
        rows.append(x)
        x = inverse(x)
        if x == first:
            return [bytes(c) for c in zip(*rows, strict=True)]


def marks(masks, j, t):
    raw = masks[j]
    left = masks[max(j-2, 0)]
    right = masks[j+1]
    wait = j > 1 and not raw[t-2] and not (left[t-2] and not left[t-1])
    visible_long = bool(raw[(t+1) % len(raw)] or (right[t-1] and not right[t]))
    return wait, visible_long


def check(piles, stats):
    n = len(piles)
    length = len(piles[0])
    zero = bytes(length)
    masks = [zero]
    for j in range(1, n):
        masks.append(bytes(int(bool(x and y)) for x, y in zip(piles[j-1], piles[j], strict=True)))
    masks.append(zero)
    piles = piles+[zero]
    stats["cycles"] += 1
    stats["rows"] += length
    for j in range(1, n):
        raw = masks[j]
        for t, hit in enumerate(raw):
            if not hit or raw[t-1]:
                continue
            birth = t
            while piles[j][birth-1]:
                birth -= 1
            gap = 1
            while not raw[t-gap-1]:
                gap += 1
            end = (t+1) % length
            long = bool(t > birth or raw[end])
            visible = bool(piles[j][birth] > 1 or piles[j+1][birth])
            a, q = marks(masks, j, t)
            assert (a, q) == (t > birth, long and visible), (n, j, t)
            last = t
            while raw[(last+1) % length]:
                last = (last+1) % length
            right = masks[j+1]
            assert q == bool(right[last-1] and not right[last] and not right[(last+1) % length])
            stats["first"] += 1
            stats["wait"] += a
            stats["long"] += q
            if gap <= 5:
                assert a == (gap % 2 == 0)
            else:
                stats["left"] += 1
                stats["left1"] += not a
            if not raw[end] and a:
                stats["right"] += 1
                stats["right1"] += q


def all_cycles(limit):
    stats = Counter()
    for n in range(2, limit+1):
        unseen = set(states(n))
        while unseen:
            piles = columns(next(iter(unseen)))
            unseen.difference_update(zip(*piles, strict=True))
            check(piles, stats)
    return stats


def packed(n):
    stats = Counter()
    check(reference["inverse_columns"](n)[:-1], stats)
    return stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=10)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("all", args.limit, dict(all_cycles(args.limit)))
    for width in args.widths or [25, 29, 31, 35]:
        print(width, dict(packed(width)), flush=True)

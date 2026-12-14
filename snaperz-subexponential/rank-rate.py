"""Measure the fresh two-cover test on a literal packed lap. See rank-rate.md."""

import argparse
from bisect import bisect_left
from collections import defaultdict
from math import isqrt
from typing import NamedTuple

from rank_cover import contacts
from rank_gap_escape import mirror
from rank_window_arcs import packed


class Rectangle(NamedTuple):
    a: int
    b: int
    start: int
    end: int
    first: int  # earliest possible end (exclusive) of a left cover
    last: int   # latest possible start of a right cover


def meetings(rows):
    n = len(rows[0])
    hits = [[] for _ in range(n+1)]
    for t, row in enumerate(rows):
        mask = contacts(row)
        while mask:
            i = mask.bit_length()-1
            hits[i].append(t)
            mask ^= 1 << i
    return hits


def rectangles(hits, p):
    """Maximal free rectangles with full coverage, using half-open times."""
    n = len(hits)-1
    gaps = []
    for times in hits:
        gaps.append([(s+1, t) for s, t in zip([-1]+times, times+[p]) if t-s > 4])
    for a in range(n-1):
        for b in range(a+2, n+1):
            i = j = 0
            while i < len(gaps[a]) and j < len(gaps[b]):
                r, s = gaps[a][i]
                v, w = gaps[b][j]
                i += s <= w
                j += w <= s
                start, end = max(r, v), min(s, w)
                if end-start < 4:
                    continue
                first, last = start, end
                for c in range(a+1, b):
                    times = hits[c]
                    lo = bisect_left(times, start)
                    hi = bisect_left(times, end, lo)
                    if lo == hi:
                        break
                    first = max(first, times[lo]+1)
                    last = min(last, times[hi-1])
                else:
                    yield Rectangle(a, b, start, end, first, last)


def fresh(words, k):
    """Earliest nonconstant occurrences in (time, site) order."""
    seen = set()
    starts = [[] for _ in words]
    for t in range(len(words[0])-k+1):
        for j, word in enumerate(words):
            part = word[t:t+k]
            if part not in seen:
                seen.add(part)
                if part.count(part[:1]) < k:
                    starts[j].append(t)
    return starts


def pack(rows, hits, boxes, starts, site, k, overlap, quota):
    """Most pairs of exact overlap at one range with quota words per side."""
    count = 0
    n = len(rows[0])

    def cover(s, box):
        end = s
        for cut in range(box.a+1, box.b):
            times = hits[cut]
            i = bisect_left(times, s)
            if i == len(times) or times[i] >= box.end:
                return box.end+1
            end = max(end, times[i]+1)
        return end

    def finish(s):
        i = bisect_left(starts, s)+quota-1
        return starts[i]+k if i < len(starts) else len(rows)+1

    for rect in boxes:
        a, b, r, t, first, last = rect
        if t-r < 2*(quota+k-1)+overlap or first-last > overlap:
            continue
        if not rows[r][a] <= site < (rows[r][b] if b < n else n):
            continue

        # The first cover starts at r, the second at v. The first ends
        # just before v+overlap, where the second exclusive part starts.
        while r < t:
            left = finish(r)
            if left >= t:
                break
            v = max(left, cover(r, rect)-overlap)
            right = finish(v+overlap)
            if right > t:
                break
            r = max(right, cover(v, rect))
            if r > t:
                break
            count += 1
    return count


def literal(rows, words, k, quota):
    """Independent enumeration of all intervals, overlap lengths and sites."""
    n, p = len(words), len(rows)
    owners = {}
    for j, word in enumerate(words):
        for i in range(p-k+1):
            key = word[i:i+k]
            if len(set(key)) > 1:
                owners[key] = min(owners.get(key, (p, n)), (i, j))
    prefix = [[0] for _ in words]
    for t in range(p):
        for j, word in enumerate(words):
            count = owners.get(word[t:t+k]) == (t, j)
            prefix[j].append(prefix[j][-1]+count)

    components = {}
    for r in range(p):
        seen, visitors = 0, {}
        for t in range(r+1, p+1):
            seen |= contacts(rows[t-1])
            visitors.update((x, i) for i, x in enumerate(rows[t-1]))
            ranges = {}
            for j, i in visitors.items():
                a, b = i, i+1
                while (seen >> a) & 1:
                    a -= 1
                while (seen >> b) & 1:
                    b += 1
                ranges[j] = a, b
            components[r, t] = ranges

    # Process by increasing right endpoint. A valid interval can follow
    # precisely the earlier intervals with ends at or before r.
    dp = {}
    for t in range(2*k, p+1):
        for r in range(t-2*k+1):
            for v in range(r+k, t-k+1):
                for u in range(v, min(v+isqrt(k), t-k)+1):
                    for j, span in components[r, t].items():
                        q = prefix[j]
                        if min(q[v-k+1]-q[r], q[t-k+1]-q[u]) < quota:
                            continue
                        if components[r, u].get(j) != span or components[v, t].get(j) != span:
                            continue
                        key = span, j, u-v
                        if key not in dp:
                            dp[key] = [0]*(p+1)
                        dp[key][t] = max(dp[key][t], 1+max(dp[key][:r+1]))
    return {key: max(counts) for key, counts in dp.items()}


def scan(n, check=False):
    rows = list(packed(n))
    p = len(rows)
    words = list(map(bytes, zip(*map(mirror, rows))))
    hits = meetings(rows)
    boxes = defaultdict(list)
    for rect in rectangles(hits, p):
        boxes[rect.a, rect.b].append(rect)
    best = 1
    k = 2
    while 2*k <= p and (check or 2*k*(best+1)**2 <= p):
        starts = fresh(words, k)
        if check:
            for quota in {1, k, 2*k}:
                expected = literal(rows, words, k, quota)
                actual = {}
                for span, group in boxes.items():
                    for j, marked in enumerate(starts):
                        for h in range(isqrt(k)+1):
                            count = pack(rows, hits, group, marked, j, k, h, quota)
                            if count:
                                actual[span, j, h] = count
                if actual != expected:
                    raise AssertionError((n, k, quota, actual, expected))

        for j in sorted(range(n), key=lambda j: -len(starts[j])):
            maximum = isqrt(len(starts[j])//(2*k))
            if maximum <= best:
                break
            for group in boxes.values():
                for h in range(isqrt(k)+1):
                    upper = maximum
                    while upper > best:
                        m = (upper+best+1)//2
                        if pack(rows, hits, group, starts[j], j, k, h, m*k) >= m:
                            best = m
                        else:
                            upper = m-1
        k *= 2
    return p, best


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", type=int, nargs="+")
    parser.add_argument("--check", action="store_true", help="enumerate every split at small widths")
    args = parser.parse_args()
    print("n p H")
    for width in args.widths:
        print(width, *scan(width, args.check))

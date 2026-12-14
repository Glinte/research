"""Exact enumeration of delayed attachments to connected controlled-swap tapes."""

from collections import Counter, deque
from fractions import Fraction
from itertools import pairwise

from paired_layers import masks, step


def dyck(m, j=0, least=0):
    if j == m:
        yield 0
    else:
        for i in range(least, 3*j+1):
            for tail in dyck(m, j+1, i+1):
                yield (1 << i) | tail


def endpoints(word, phase):
    while word:
        site = (word & -word).bit_length() - 1
        yield site + (site % 2 == phase)
        word &= word - 1


def launches(right, joins, m):
    """For each phase, count attachments with a positive last contact time."""
    p = len(right)
    upcoming = [-1]*(m-1)
    stop = [0]*p
    for t in reversed(range(2*p)):
        for i in joins[t % p]:
            upcoming[i] = t
        if t < p:
            stop[t] = max(t+1, max(upcoming, default=t))
    peak = max(right)
    queue = deque()
    j = 0
    for t, end in enumerate(stop):
        while queue and queue[0] < t:
            queue.popleft()
        while j < end:
            while queue and right[queue[-1] % p] <= right[j % p]:
                queue.pop()
            queue.append(j)
            j += 1
        yield peak - right[queue[0] % p]


def census(m):
    """Return one-phase population, total launches in both phases, slack pairs."""
    seen = set()
    schedule = masks(m)
    waiting = 0
    counts = Counter()
    for word in dyck(m):
        if word in seen:
            continue
        right, joins, slack = [], [], []
        phase = 0
        while phase or word not in seen:
            if not phase:
                seen.add(word)
            h = tuple(endpoints(word, phase))
            right.append(h[-1])
            joins.append([i for i, (a, b) in enumerate(pairwise(h)) if b-a <= 2])
            slack.append(3*m-2-word.bit_length())
            word = step(word, schedule[phase])
            phase ^= 1
        if len(set().union(*joins)) == m-1:
            waiting += sum(launches(right, joins, m))
            permanent = 3*m-2-max(right)
            counts.update((d, permanent) for d in slack)
    return sum(counts.values())//2, waiting, counts


def bounds(limit):
    z = Fraction(4, 27)
    b = Fraction(3, 2)
    partial = 0
    for m in range(1, limit+1):
        count, waiting, counts = census(m)
        tail = sum(c*(b**d/(2*z) - b**e)
                   for (d, e), c in counts.items()) * z**m/2
        partial += z**m*count
        yield m, count, waiting, 1/(partial+tail)


if __name__ == "__main__":
    import sys

    for m, count, waiting, lower in bounds(int(sys.argv[1])):
        print(m, count, waiting, f"{waiting/(2*count):.6f}", f"{float(lower):.6f}",
              flush=True)


def packed_sets(m, horizon=0):
    """Collect tapes and delayed pairs in the recursive split, by size and phase."""
    tapes = [[set(), set()] for _ in range(m+1)]
    pairs = [[set(), set()] for _ in range(m+1)]
    root, start = (1 << m) - 1, (m-1) % 2
    word, phase = root, start
    schedule = masks(m)
    next_join = [0]*m
    t = 0
    while True:
        t -= 1
        phase ^= 1
        word = step(word, schedule[phase])
        h = tuple(endpoints(word, phase))
        sites = [s for s in range(word.bit_length()) if word >> s & 1] + [3*m]
        for j in range(1, m):
            if h[j] - h[j-1] <= 2:
                next_join[j] = t
        stack = [(0, m)]
        while stack:
            lo, hi = stack.pop()
            local_phase = (phase-sites[lo]) % 2
            local = (word & ((1 << sites[hi])-1)) >> sites[lo]
            tapes[hi-lo][local_phase].add(local)
            if hi-lo == 1:
                continue
            tick, cut = max((next_join[j], j) for j in range(lo+1, hi))
            if tick == t:
                continue
            if tick-t > horizon:
                a = sites[cut]-sites[lo]
                pairs[cut-lo][local_phase].add((local & ((1 << a)-1), a))
            stack.extend(((lo, cut), (cut, hi)))
        if (word, phase) == (root, start):
            break
    return tapes, pairs


def packed_splits(m, horizon=0):
    """Return R and W by size, taking the larger phase count in each column."""
    tapes, pairs = packed_sets(m, horizon)
    return [(max(map(len, x)), max(map(len, y))) for x, y in zip(tapes, pairs)]

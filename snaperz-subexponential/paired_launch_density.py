"""Scan the observed attachment choices using moving maxima on one packed lap."""

from collections import Counter

from paired_launch import endpoints
from paired_layers import masks, step


def split_choices(m, horizon):
    """Yield the split choices after the horizon, by packed phase in reverse order."""
    root, start = (1 << m) - 1, (m-1) % 2
    word, phase = root, start
    schedule = masks(m)
    next_join = [0]*m
    peaks = [[] for _ in range(m)]
    t = 0
    while True:
        t -= 1
        phase ^= 1
        word = step(word, schedule[phase])
        h = tuple(endpoints(word, phase))
        sites = [s for s in range(word.bit_length()) if word >> s & 1]
        for j, u in enumerate(h):
            if j and u-h[j-1] <= 2:
                next_join[j] = t
            while peaks[j] and peaks[j][-1][1] <= u:
                peaks[j].pop()
            peaks[j].append((t, u))
        stack = [(0, m)]
        choices = []
        while stack:
            lo, hi = stack.pop()
            if hi-lo == 1:
                continue
            tick, cut = max((next_join[j], j) for j in range(lo+1, hi))
            if tick-t <= horizon:
                continue
            end = max(t+horizon+1, max(next_join[lo+1:cut], default=t))
            # The rightmost mark of the left part evolves in isolation up to tick.
            peak = next(value for time, value in peaks[cut-1] if time < end)
            left = (word & ((1 << sites[cut])-1)) >> sites[lo]
            choices.append(((left, (phase-sites[lo]) % 2), sites[cut]-2-peak))
            stack.extend(((lo, cut), (cut, hi)))
        yield choices
        if (word, phase) == (root, start):
            break


def histogram(m, horizon, k):
    """Count packed phases by their number of splits complete through k."""
    seen = {}
    for choices in split_choices(m, horizon):
        for tape, level in choices:
            if level <= k:
                seen[tape] = seen.get(tape, 0) | (1 << (level-1))
    target = (1 << k)-1
    return Counter(sum(seen.get(tape) == target for tape, _ in choices)
                   for choices in split_choices(m, horizon))


if __name__ == "__main__":
    import sys

    print(dict(sorted(histogram(*map(int, sys.argv[1:])).items())))

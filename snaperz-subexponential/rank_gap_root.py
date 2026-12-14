"""Root prefix event graph. Literal construction, then path counting."""

import argparse
from collections import Counter, defaultdict
from typing import NamedTuple

from rank_cover import contacts, step
from rank_gap_word import previous


class Event(NamedTuple):
    cut: int
    row: tuple


def local_children(parent):
    """All children of a marked row, including those unreachable from cut one.

    Run the isolated inverse through the previous contact at the given cut.
    The cost may be exponential, even for an empty answer.
    """
    b = parent.cut
    row = previous(parent.row)
    history = []
    while not (contacts(row) >> b & 1):
        history.append(row[:b])
        row = previous(row)
    initial = contacts(row)
    last = [0 if initial >> a & 1 else -1 for a in range(b)]
    for t, x in enumerate(reversed(history), 1):
        mask = contacts(x)
        old = last.copy()
        for a in range(1, b):
            if mask >> a & 1:
                last[a] = t
        minimum = min(last[1:])
        for a in range(1, b):
            if last[a] == t and 0 <= old[a] < minimum:
                yield Event(a, x)


def graph(n, cap=None):
    """Scan ordinary outputs, retaining only types reached from cut one."""
    if n < 2:
        raise ValueError("use at least two particles")
    children = {}
    hits = Counter()
    pending = [[] for _ in range(n)]
    last = [0]*n
    row = (0,)*n
    tick = 0
    while True:
        if tick == cap:
            raise RuntimeError("cap reached before return")
        tick += 1
        row = step(row)
        mask = contacts(row)
        ready = []
        for a in range(1, n):
            if mask >> a & 1:
                if a == 1 or pending[a]:
                    ready.append((a, last[a]))
                last[a] = tick
        for a, old in ready:
            # Every pending child forces a contact at each cut below a
            # after old. At a=1 the requirement is empty.
            b = a+1
            while b < n and last[b] > old:
                b += 1
            event = Event(a, row[:b])
            hits[event] += 1
            seen = tuple(pending[a])
            if children.setdefault(event, seen) != seen:
                raise AssertionError("children depend on occurrence")
            pending[a] = []
            if b < n:
                pending[b].append(event)
        if not row[-1]:
            assert not any(pending)
            return children, hits


def paths(children, n):
    """Number of paths from each event to the full-width sinks."""
    count = Counter()
    for event in sorted(children, key=lambda x: -len(x.row)):
        if len(event.row) == n:
            count[event] = 1
        if not count[event]:
            raise ValueError("missing path to a full-width event")
        for child in children[event]:
            count[child] += count[event]
    return count


def statistics(children, n):
    """Count all paths and those taking each possible number of edges."""
    counts = paths(children, n)
    depths = defaultdict(Counter)
    parents = Counter()
    worst = Counter()
    for event in sorted(children, key=lambda x: -len(x.row)):
        if len(event.row) == n:
            depths[event][0] = 1
            worst[event] = 1
        else:
            worst[event] *= parents[event]
        for child in children[event]:
            parents[child] += 1
            worst[child] = max(worst[child], worst[event])
            for d, k in depths[event].items():
                depths[child][d+1] += k
    starts = [event for event in children if event.cut == 1]
    total = Counter()
    for event in starts:
        total.update(depths[event])
    period = sum(counts[x] for x in starts)
    assert sum(total.values()) == period
    return (n, period, len(starts), len(children), sum(parents.values()),
            sum(len(x.row) == n for x in children), max(total),
            sum(worst[x] for x in starts)), total


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="+", type=int)
    parser.add_argument("--cap", type=int, default=2_000_000)
    parser.add_argument("--depths", action="store_true")
    args = parser.parse_args()
    print("n period starts nodes edges sinks depth product_bound")
    for n in args.widths:
        children, hits = graph(n, args.cap)
        assert paths(children, n) == hits
        stats, hist = statistics(children, n)
        print(*stats, flush=True)
        if args.depths:
            print("  paths by depth", *(hist[d] for d in range(max(hist)+1)))

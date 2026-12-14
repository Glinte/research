"""One marked contact per maximal witness, with both exteriors eligible."""

from typing import NamedTuple

from rank_cover import contacts, step
from rank_gap_root import Event
from rank_gap_word import previous


class Link(NamedTuple):
    """Where the child ends, relative to the parent in time and rank."""
    delay: int
    left: int
    event: Event


def normalize(row):
    return tuple(x-row[0] for x in row)


def witnesses(row, last, tick):
    """The event at each contacting cut. Skip cuts with unknown previous hit."""
    hits = {}
    for c in range(1, len(row)):
        if row[c]-row[c-1] <= 1:
            hits[c], last[c] = last[c], tick
    for c, s in hits.items():
        if s < 0:
            continue
        a, b = c-1, c+1
        while last[a] > s:
            a -= 1
        while last[b] > s:
            b += 1
        yield c, s, a, b, Event(c-a, normalize(row[a:b]))


def unpack(event):
    """Recover every placement of every child by isolated inversion.

    Runs once per tick of the gap. A child of a translated occurrence
    has the same relative time, rank interval and normalized label.
    """
    bit = 1 << event.cut
    history = [event.row]
    row = previous(event.row)
    while not contacts(row) & bit:
        history.append(row)
        row = previous(row)
    n = len(row)
    hits = contacts(row)
    last = [0 if hits >> c & 1 else -1 for c in range(n+1)]
    pending = []
    for tick, row in enumerate(reversed(history[1:]), 1):
        for c, s, a, b, v in witnesses(row, last, tick):
            if a == event.cut or b == event.cut:
                pending.append((tick, a, b, v))
    # The other exterior must survive until the parent tick too.
    # A simultaneous first hit goes to the smaller of the two cuts.
    final = contacts(event.row)
    links = []
    for tick, a, b, v in pending:
        other = b if a == event.cut else a
        if final >> other & 1 and other < event.cut:
            continue
        if last[other] <= tick:
            links.append(Link(len(history)-tick, a, v))
    return len(history), tuple(links)


class Forest:
    """Select the first occurrence of every normalized mark for its parent."""

    def __init__(self, n, *, prefix=False):
        if type(n) is not int or n < 2:
            raise ValueError("use at least two particles")
        self.n = n
        children = self.children = {None: []}
        span = self.span = {}
        self.first = {}
        last = [0]*(n+1)
        waiting = [set() for _ in last]
        row = (0,)*n
        t = 0
        while True:
            t += 1
            row = step(row)
            arrivals = []
            for c, s, a, b, v in witnesses(row, last, t):
                if prefix and a:
                    continue
                # Cuts drain in increasing order for the tie rule.
                for item in waiting[c]:
                    u, i, j, child = item
                    other = i if j == c else j
                    if 0 < other < n:
                        waiting[other].remove(item)
                    assert a <= i and j <= b and t > u > s
                    children.setdefault(v, []).append(Link(t-u, i-a, child))
                waiting[c].clear()
                if v not in span:
                    children.setdefault(v, [])
                    span[v] = t-s
                    self.first[v] = (t, a, row[c-1])
                    arrivals.append((t, a, b, v))
                else:
                    assert span[v] == t-s
            for item in arrivals:
                _, a, b, v = item
                if a:
                    waiting[a].add(item)
                if b < n:
                    waiting[b].add(item)
                if not a and b == n:
                    children[None].append(Link(-t, 0, v))
            if not row[-1]:
                break
        assert not any(waiting)
        self.period = t
        for group in children.values():
            group.sort()

    def placements(self):
        """Lift the selected forest to one physical occurrence per type."""
        todo = [(0, 0, None)]
        while todo:
            t, a, v = todo.pop()
            if v is not None:
                yield t, a, v
            todo.extend((t-e.delay, a+e.left, e.event) for e in self.children[v])

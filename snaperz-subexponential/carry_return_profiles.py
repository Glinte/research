"""Ordered visits to sampled running minima of particle depths."""

from typing import NamedTuple

from rank_history import D, U, Walks, sweep


class Record(NamedTuple):
    move: int
    right: int
    after: int
    delay: int = 0
    branch: int = 0


def profiles(row, samples):
    """Use zero-based ranks. The first entry of each profile is its depth."""
    tail = ()
    result = []
    for i in reversed(range(len(row))):
        a = i-row[i]
        tail = tuple(min(v, a) for v in tail)
        node = (a,) + tail
        result.append(node)
        if i in samples:
            tail = node
    return tuple(reversed(result))


def with_branch(visit, neighbor, sampled):
    if visit.right or not neighbor:
        return Record(*visit)
    return Record(*visit, neighbor.count(neighbor[0])-1 + int(sampled))


def recorded(row, samples):
    """One sweep except for elapsed times, supplied by a clock on each node."""
    after, events = sweep(row)
    states = profiles(row, samples) + ((),)
    data = {(i, states[i]): with_branch(c, states[i+1], i+1 in samples)
            for (i, _), c in events.items()}
    return after, data


def cap(node, depth):
    return (depth,) + tuple(min(depth, x) for x in node[1:])


def parent(node):
    return cap(node, node[0]-1)


def branches(node):
    """Possible choices for a child, including the branch that raises no sample."""
    return range(node.count(node[0]))


def child(node, branch):
    return (node[0]+1,)*(branch+1) + node[branch+1:]


def direction(c):
    # A stay consumes a record without using an edge. Indexed by nonnegative
    # numbers for children, -1 for the parent.
    return c.branch if c.move == U else -1 if c.move == D else None


class TreeWalks(Walks):
    """Read independently offered visit words on a rooted profile tree."""

    def count(self, x, edge):
        if not x:
            return 0
        key = x, edge
        if key not in self.cache:
            if self.w.children[x]:
                a, b = self.w.children[x]
                count = self.count(a, edge) + self.count(b, edge)
            else:
                count = int(direction(self.w.value[x]) == edge)
            self.cache[key] = count
        return self.cache[key]

    def exits(self, stacks, end, used, origin):
        """Counts for the prefix ending at end after used departures there."""
        w = self.w
        counts = {}
        todo = [(end, None, used)]
        while todo:
            v, back, k = todo.pop()
            if k:
                counts[v] = k
            part = w.slice(stacks.get(v, 0), 0, k)
            # If origin is below v, the next child towards it is unique.
            a = v[0]
            below = origin[0] >= a and cap(origin, a) == v
            toward = cap(origin, a+1) if below and origin[0] > a else None
            if back != -1:
                need = self.count(part, -1) + (not below)
                if need:
                    if not a:
                        return None
                    u = parent(v)
                    edge = v.count(a)-1
                    length = self.select(stacks.get(u, 0), edge, need)
                    if length is None:
                        return None
                    todo.append((u, edge, length))
            for edge in branches(v):
                if edge == back:
                    continue
                u = child(v, edge)
                need = self.count(part, edge) + (u == toward)
                if need:
                    length = self.select(stacks.get(u, 0), -1, need)
                    if length is None:
                        return None
                    todo.append((u, -1, length))
        return counts

    def read(self, stacks, ticks, origin):
        # The final arrival can be at a node with no offered departures.
        ends = {origin}
        for v, x in stacks.items():
            ends.add(v)
            if v[0] and self.count(x, -1):
                ends.add(parent(v))
            ends.update(child(v, b) for b in branches(v) if self.count(x, b))
        for end in sorted(ends):
            low, high = 0, min(ticks, self.w.size[stacks.get(end, 0)])
            while low <= high:
                mid = (low+high)//2
                counts = self.exits(stacks, end, mid, origin)
                if counts is None or sum(counts.values()) > ticks:
                    high = mid-1
                elif sum(counts.values()) == ticks:
                    return end, counts
                else:
                    low = mid+1
        return None

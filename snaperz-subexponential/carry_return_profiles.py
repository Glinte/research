"""Ordered visits to sampled running minima of particle depths."""

from functools import cache
from typing import NamedTuple

from level_history import Check as Projections
from local_history import Predictor, Work
from local_history_words import Words
from rank_history import (
    D, END, F, FAR, J, U, RULE, Prefix, RankHistories, Timings, Visit, Walks, invalid, near_in,
    near_out, nested_time, not_head, not_last, receive_down, receive_up, send_up,
    sweep, tie_in, tie_out,
)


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
        # At a node on the path from origin to the endpoint, its last
        # departure towards the endpoint identifies the next path edge.
        seen = set()
        end = origin
        while end not in seen:
            seen.add(end)
            x = stacks.get(end, 0)
            low, high = 0, min(ticks, self.w.size[x])
            best = None
            while low <= high:
                mid = (low+high)//2
                counts = self.exits(stacks, end, mid, origin)
                if counts is None or sum(counts.values()) > ticks:
                    high = mid-1
                elif sum(counts.values()) == ticks:
                    return end, counts
                else:
                    best, low = mid, mid+1
            if best is None or best == self.w.size[x]:
                return None
            edge = direction(self.w.at(x, best))
            if edge == -1 and end[0]:
                end = parent(end)
            elif edge in branches(end):
                end = child(end, edge)
            else:
                return None
        return None


def left_node(node, sampled):
    """The unique left profile at gap one, or at a new tie with this parent."""
    return (node[0],) * int(sampled) + node


def initial(i, node):
    """Fictitious previous departure for first arrival at this node."""
    if len(set(node)) == 1:  # on the branch containing the packed start
        return Record(J if node[0] == i else U, 0, 0, branch=len(node)-1)
    return Record(D, 0, 0)


def plain(c):
    return Visit(*c[:4])


def invalid_pair(before, c):
    if invalid(before, plain(c)):
        return 1
    # A previous tie stays on the same right child across a stay
    # or across a matched excursion. D instead enters from the parent.
    if not before.right and not c.right and before.move != D and c.branch != before.branch:
        return 1
    return None


@cache
def invalid_letter(i, node, sampled, last):
    def check(c):
        if last:
            if not_last(c) or c.branch:
                return 1
        elif c[:3] not in RULE:
            return 1
        if (c.move == D and not node[0]) or (c.move == U and node[0] == i):
            return 1
        if c.branch not in branches(node) or (c.branch and c.right):
            return 1
        if sampled:
            if (node[1] < node[0]) != (c.right == FAR):
                return 1
            if not c.right and not c.branch:
                return 1
        return None
    return check


@cache
def filter_branch(projection, branch):
    def chosen(c):
        return projection(c) if c.branch == branch else None
    return chosen


@cache
def receive_child(branch):
    def projection(before, c):
        return receive_up(before, c) if before.branch == branch else None
    return projection


def outgoing(c):
    return c.after if c.move == U else None


def chosen_child(c):
    return c.branch if c.move == U else None


@cache
def new_tie(sampled):
    def projection(before, c):
        if not c.right and (before.move == D or before.right == 1):
            return c.branch - int(sampled)
        return None
    return projection


class Verify:
    """Compare proposed per-node records without reconstructing the sweep word."""

    def __init__(self, words, samples):
        self.w = words
        self.samples = frozenset(samples)
        self.walks = TreeWalks(words)
        self.maps = Projections(words)
        self.timings = Timings(words)

    def prefix(self, n, offers, ticks, exclude_return=True, past=None, positions=None):
        w = self.w
        if past is None:
            past, positions = {}, (0,)*n
        stacks = [{} for _ in range(n)]
        for (i, node), x in offers.items():
            stacks[i][node] = x
        data, counts, nodes = past.copy(), {}, []
        for i, origin in enumerate(profiles(positions, self.samples)):
            path = self.walks.read(stacks[i], ticks, origin)
            if path is None:
                return None
            end, used = path
            nodes.append(end)
            for node, k in used.items():
                key = i, node
                part = w.slice(offers[key], 0, k)
                data[key] = w.join(past.get(key, 0), part)
                counts[key] = k
        ends = tuple(i-v[0] for i, v in enumerate(nodes))
        if ends[0] or any(x > y or y > i for i, (x, y) in enumerate(zip(ends, ends[1:]), 1)):
            return None
        if profiles(ends, self.samples) != tuple(nodes):
            return None
        if ticks and exclude_return and (not ends[-1] or w.size[data[n-1, (n-1,)]] != 1):
            return None
        if not self.check(data, ends, tuple(nodes)):
            return None
        return Prefix(ends, counts)

    def check(self, data, ends, nodes):
        w, image = self.w, self.maps.image
        give, take, deferred = {}, {}, set()
        n = len(ends)
        for i, node in data.keys() | set(enumerate(nodes)):
            x = data.get((i, node), 0)
            last, sampled = i == n-1, i+1 in self.samples
            if (image(x, invalid_letter(i, node, sampled, last)) or
                    (not i and image(x, not_head))):
                return False
            start = w.letter(initial(i, node))
            pairs = full = w.join(start, x)
            if node == nodes[i]:
                right = () if last else nodes[i+1]
                gap = 0 if last else min(2, ends[i+1]-ends[i])
                end = with_branch(Visit(END, gap, 0), right, sampled)
                full = w.join(pairs, w.letter(end))
            if image(full, invalid_pair, True):
                return False

            # Incoming motions of this particle from its left neighbor.
            basic = image(x, plain)
            if i:
                take_left = i in self.samples
                base = left_node(node, take_left)
                take[i-1, base, "near"] = image(pairs, near_in, True)
                take[i-1, base, "entry"] = image(x, chosen_child)
                take[i-1, base, "wait"] = self.timings.words(basic, True)[0]
                opening = left_node(parent(node), take_left)
                k = node.count(node[0])-1 + int(take_left)
                take[i-1, opening, k, "tie"] = image(pairs, tie_in, True)
            if last:
                continue

            # A move from one node must match the next arrival from that
            # same edge. An exited child also gives the elapsed durations.
            k = node.count(node[0])-1
            base = parent(node)
            take[i, base, k, "up"] = image(full, receive_down, True)
            give[i, base, k, "down"] = image(x, send_up)
            for b in branches(node):
                give[i, node, b, "up"] = image(x, filter_branch(outgoing, b))
                take[i, node, b, "down"] = image(full, receive_child(b), True)
                give[i, node, b, "tie"] = image(x, filter_branch(tie_out, b))
            give[i, node, "near"] = image(x, near_out)
            give[i, node, "entry"] = image(full, new_tie(sampled), True)
            inner, outer = self.timings.words(basic, False)
            if k or not node[0]:
                if inner or outer:
                    return False
            else:
                give[i, base, "delay"] = inner
                give[i, base, "wait"] = outer
            take[i, node, "delay"] = image(x, nested_time)
            if x and node == nodes[i]:
                previous = w.at(x, w.size[x]-1)
                if previous.move == U and previous.right == FAR:
                    deferred.add((i, node, "delay"))

        for key in deferred:
            x = give.get(key, 0)
            if not x:
                return False
            give[key] = w.slice(x, 0, w.size[x]-1)
        return all(w.equal(give.get(key, 0), take.get(key, 0))
                   for key in give.keys() | take.keys())


class ProfileHistories(RankHistories):
    """Use the ordinary rank predictor with the sampled node verifier."""

    def literal(self, row):
        after, records = recorded(row, self.verify.samples)
        w = self.words
        for key, visit in records.items():
            history = self.histories.get(key)
            if not history:
                continue
            x = history.data
            prior = w.at(x, w.size[x]-1)
            if prior.move == U and prior.right == FAR:
                i, node = key
                origin = (i,)*len(node)
                stacks = {v: h.data for (j, v), h in self.histories.items() if j == i}
                before = self.verify.walks.exits(stacks, node, w.size[x]-1, origin)
                delay = sum(w.size[y] for y in stacks.values()) - sum(before.values())
                records[key] = visit._replace(delay=delay)
        return after, records

    def packed(self, n, samples=None):
        """Use all ranks by default. An empty sample recovers position visits."""
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.words = Words()
        self.verify = Verify(self.words, range(n) if samples is None else samples)
        if any(type(s) is not int or s < 0 or s >= n for s in self.verify.samples):
            raise ValueError("samples must be zero-based ranks")
        self.histories = {}
        self.work = Work()
        row = (0,)*n
        while True:
            after, records = self.literal(row)
            if not after[-1]:
                break
            self.work.rounds += 1
            result = self.propose(row, after, records)
            if result is not None:
                row, exhausted = result
                if exhausted:
                    continue
                after, records = self.literal(row)
                if not after[-1]:
                    break
                self.work.conflicts += 1
            for key, c in records.items():
                if key not in self.histories:
                    self.histories[key] = Predictor(self.words)
                self.histories[key].put(c)
            row = after
            self.work.literals += 1

        period = self.work.copied + self.work.literals + 1
        last = self.histories.get((n-1, (0,)))
        visits = (self.words.size[last.data] if last else 0) + (row[-1] == n-1)
        epsilon = visits % 2 if n > 1 else 0
        return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-n+1)

"""Count a packed Snaperz lap from visits to arbitrary finite site states."""

from typing import NamedTuple

from carry_return_stacks import Inconsistent, Recorder, compare, group_pairs, require, verify
from local_history import Predictor, Work, inverse
from local_history_words import Words


class Cell(NamedTuple):
    pile: int
    right: int
    incoming: int
    neighbors: tuple
    former: tuple

    def flow(self):
        return self.pile * (1 - self.right) - (self.pile > 0)

    def update(self):
        return self.pile + self.incoming - self.flow()


class Port(NamedTuple):
    support: int
    flux: int
    label: int
    former: int


class Frame(NamedTuple):
    row: tuple
    labels: tuple
    recorders: tuple
    counts: dict


def adjacent(labels, i):
    return labels[i - 1] if i else -1, labels[i + 1] if i + 1 < len(labels) else -1


class SiteStacks:
    """A finite automaton at each site chooses the stack for the current tick."""

    def __init__(self, size, state, wire=None, split=False):
        self.size = size
        self.state = state
        self.wire = wire
        self.split = split
        self.words = Words()
        self.histories = {}
        self.work = Work()

    @classmethod
    def piles(cls, cap):
        """One label for each pile below the cap and one for all others."""
        return cls(cap + 1, lambda prior, i, pile, right, incoming: min(pile, cap))

    @classmethod
    def contexts(cls, bits):
        """Classify by this site's last bits support values, padding with zero."""
        size = 1 << bits

        def state(prior, i, pile, right, incoming):
            return (2 * max(prior, 0) + (pile > 0)) % size

        return cls(size, state)

    def ports(self, wire):
        """Use independent copies of one edge machine at the two endpoints."""
        return SiteStacks(self.size, self.state, wire, self.split)

    def windows(self):
        """Store a separate visit word for each height of the routing tree."""
        return SiteStacks(self.size, self.state, self.wire, True)

    def nodes(self, n):
        return n if self.wire is None else 3 * n - 2

    def neighbors(self, labels, i, n):
        if self.wire is None:
            return adjacent(labels, i)
        left = labels[n + 2 * i - 1] if i else -1
        right = labels[n + 2 * i] if i + 1 < n else -1
        return left, right

    def record(self, recorders, previous, row):
        right = tuple(int(x > 0) for x in row[1:] + (0,))
        flows = tuple(x * (1 - b) - (x > 0) for x, b in zip(row, right))
        labels = tuple(self.state(p, i, x, right[i], flows[i - 1] if i else 0)
                       for i, (p, x) in enumerate(zip(previous, row)))
        n = len(row)
        if self.wire is not None:
            labels += tuple(self.wire(previous[n + 2 * j + side], j, right[j], flows[j])
                            for j in range(n - 1) for side in range(2))
        data = {}
        for i, v in enumerate(labels):
            if i < n:
                cell = Cell(row[i], right[i], flows[i - 1] if i else 0,
                            self.neighbors(labels, i, n), self.neighbors(previous, i, n))
            else:
                j, side = divmod(i - n, 2)
                cell = Port(right[j], flows[j], labels[j + side], previous[j + side])
            for (u, k), c in recorders[i].put(v, cell).items():
                data[i, u, k] = c
        return labels, data

    def port_channels(self, n, i, v, now, following):
        j, side = divmod(i - n, 2)
        old, nxt = now.previous[-1], following.delayed[-1]
        support, flux, a, pa = now.value
        require(v == self.wire(old, j, support, flux))
        if old < 0:
            require(pa == -1)
        else:
            yield ("time", i, old, v, 1), pa
        if nxt >= 0:
            yield ("time", i, v, nxt, 0), a
        if side:
            yield ("edge", i, v, a, 0), ((old, pa), support, flux)
        else:
            yield ("edge", i, a, v, 1), ((pa, old), support, flux)
        yield ("wire", j, v, side), (old, support, flux)

    def channels(self, n, start, i, v, now, following):
        if i >= n:
            yield from self.port_channels(n, i, v, now, following)
            return
        cell = now.value
        x, right, incoming, (a, b), (pa, pb) = cell
        old, nxt = now.previous[-1], following.delayed[-1]
        require(0 <= x <= n and right in (0, 1))
        require(v == self.state(old, i, x, right, incoming))
        if old < 0:
            require(x == start[i] and (pa, pb) == (-1, -1))
        else:
            yield ("time", i, old, v, 1), (x, (pa, pb))
        if nxt >= 0:
            yield ("time", i, v, nxt, 0), (cell.update(), (a, b))
        if i:
            link = i - 1 if self.wire is None else n + 2 * i - 1
            yield ("edge", link, a, v, 1), ((pa, old), int(x > 0), incoming)
        else:
            require(a == -1 and incoming == 0 and x < n)
        if i + 1 < n:
            link = i if self.wire is None else n + 2 * i
            yield ("edge", link, v, b, 0), ((old, pb), right, cell.flow())
        else:
            require(b == -1 and right == 0 and x <= 1)

    def prefix(self, n, firsts, streams, ticks):
        """Check proposed cumulative histories from just after the packed start."""
        if ticks < 1:
            raise ValueError("a nonempty prefix is required")
        w = self.words
        start = inverse((n,) + (0,) * (n - 1))
        offers = [{} for _ in firsts]
        for (i, v, k), name in streams.items():
            offers[i][v, k] = name
        labels, row, recorders, counts, groups = [], [], [], {}, {}
        try:
            for i, first in enumerate(firsts):
                view = verify(w, self.size, first, offers[i], ticks, self.split)
                rec = view.recorder
                recorders.append(rec)
                counts.update({(i, v, k): c for (v, k), c in view.selection.lengths.items()})
                end = rec.last[rec.height, 0]
                labels.append(end)
                if i < n:
                    row.append(w.at(view.rows[end], counts[i, end, 0] - 1).value.pile)
                for v, word in view.rows.items():
                    def project(now, following):
                        return self.channels(n, start, i, v, now, following)

                    groups.update(group_pairs(w, word, project))
            compare(w, groups)
        except Inconsistent:
            return None
        return Frame(tuple(row), tuple(labels), tuple(recorders), counts)

    def offer(self, n, firsts, trials, ticks):
        """Longest valid extension, given agreement at the first new tick."""
        streams = {}
        lengths = [0] * len(firsts)
        w = self.words
        for key, history in self.histories.items():
            data = history.data
            if key in trials:
                c = trials[key]
                data = w.join(data, w.slice(data, c.start, c.start + c.length))
            streams[key] = data
            if key[-1] == 0:
                lengths[key[0]] += w.size[data]
        lo, hi = ticks + 1, min(lengths)
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if self.prefix(n, firsts, streams, mid) is None:
                hi = mid - 1
            else:
                lo = mid
        result = self.prefix(n, firsts, streams, lo)
        assert result is not None
        exhausted = False
        for key, count in result.counts.items():
            history = self.histories[key]
            amount = count - w.size[history.data]
            if amount:
                c = trials[key]
                history.copy(c.start, amount)
                exhausted |= amount == c.length
        return lo, result, exhausted

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.words = w = Words()
        self.histories = {}
        self.work = work = Work()
        root = (n,) + (0,) * (n - 1)
        recorders = tuple(Recorder(self.size, self.split) for _ in range(self.nodes(n)))
        row, labels, ticks = root, (-1,) * len(recorders), 0
        while True:
            new = inverse(row)
            if new == root:
                break
            work.rounds += 1
            labels, actual = self.record(recorders, labels, new)
            trials = {key: c for key, h in self.histories.items() if (c := h.propose())}
            if all(key in trials and w.at(self.histories[key].data, trials[key].start) == cell
                   for key, cell in actual.items()):
                firsts = tuple(rec.first for rec in recorders)
                end, view, exhausted = self.offer(n, firsts, trials, ticks)
                work.copied += end - ticks
                work.longest = max(work.longest, end - ticks)
                ticks = end
                row, labels, recorders = view.row, view.labels, view.recorders
                if exhausted:
                    continue
                new = inverse(row)
                if new == root:
                    break
                work.conflicts += 1
                labels, actual = self.record(recorders, labels, new)
            for key, cell in actual.items():
                if key not in self.histories:
                    self.histories[key] = Predictor(w)
                self.histories[key].put(cell)
            work.literals += 1
            row = new
            ticks += 1
        period = ticks + 1
        epsilon = self.terminal(n) % 2
        return dict(period=period, epsilon=epsilon, pulses=(1 + epsilon) * period - n + 1)

    def terminal(self, n):
        w = self.words
        memo = {}

        def total(word):
            if word not in memo:
                if w.children[word]:
                    memo[word] = sum(map(total, w.children[word]))
                else:
                    memo[word] = w.value[word].value.pile
            return memo[word]

        return sum(total(h.data) for (i, v, k), h in self.histories.items()
                   if i == n - 1 and not k)

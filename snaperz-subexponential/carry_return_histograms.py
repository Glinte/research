"""Store the tie-run histogram on its own child clock."""

from functools import cache
from itertools import pairwise, zip_longest

from carry_return_profiles import initial, left_node, parent
from carry_return_stars import CENTER, HOLD, at_vertex, vertices
from carry_return_stills import (
    LONG,
    Movements,
    band_item,
    center_part,
    child_part,
    flatten,
    totals,
)
from carry_return_stills import Verify as MovementVerify
from rank_history import D


def child_head(c):
    return 1 if c.first and (c.tag or c.move == D) else None


def child_piece(previous, c):
    return child_part(previous, c, detached=True)


def first_two(part):
    counts = dict(part.counts)
    return counts.get(HOLD, 0), counts.get(LONG, 0)


def initial_counts(hist):
    return (hist+(0, 0))[:2]


def ordinary(part):
    return dict(part.counts).get(HOLD, 0)


def raw(part, size):
    """Replace the two local hold counts by their total unmarked duration."""
    counts = [(k, v) for k, v in part.counts if k not in (LONG, HOLD)]
    if size:
        counts.append((HOLD, size))
    return part._replace(counts=tuple(sorted(counts)))


def without_lengths(part):
    return raw(part, int(bool(ordinary(part))))


def malformed(hist):
    if (hist and hist[-1] <= 0) or any(x < y for x, y in pairwise(hist)):
        return 1
    return None


@cache
def at_threshold(q):
    def project(hist):
        return (hist+(0,))[q-1:q+1] if len(hist) >= q else None
    return project


class Verify(MovementVerify):
    """The extra word at grade -1 closes one histogram per child chunk."""

    detached = True

    def extract(self, data, i, v, k):
        result = super().extract(data, i, v, k)
        if result is None or i == 1:
            return result
        ticks, found = result
        n = self.w.size[self.maps.image(found[i, v, 0], child_head)]-1
        if n > 0:
            z = data.get((i, v, -1), 0)
            if self.w.size[z] < n:
                return None
            found[i, v, -1] = self.w.slice(z, 0, n)
        return ticks, found

    def unfinished(self, i, v, data, last, limit):
        """Recover the last histogram, not yet closed by another child head."""
        count, need = first_two(last)
        hist = [count] if count else []
        q = 2
        while need:
            if q > limit:
                return None
            tier = data.get((i, v, q), 0)
            groups = self.chunks.read(self.maps.image(tier, band_item))
            if not groups:
                return None
            a, b = totals(self.w.at(groups, self.w.size[groups]-1))
            if a != need:
                return None
            hist.append(need)
            q, need = q+1, b
        return tuple(hist)

    def complete(self, data, row, nodes, ends, run):
        """Recover all histograms before checking the two projections to X."""
        w, image = self.w, self.maps.image
        primary = flatten(data)
        give, take, extra = {}, {}, {}
        self.last = {}
        self.full = {}
        starts = set()
        for i, v in primary.keys() | ends.keys():
            x = primary.get((i, v), 0)
            if i+1 < len(nodes):
                for u in vertices(v, i+1 in self.samples):
                    give[i, v, u] = image(x, at_vertex(u))
            if i == 1:
                continue
            text = w.join(w.letter(initial(i, v)), x)
            center = self.chunks.read(image(text, center_part, True))
            pieces = image(text, child_piece, True)
            child = self.chunks.read(pieces)
            if center is None or child is None:
                return None
            hist = data.get((i, v, -1), 0)
            if w.size[hist] != max(0, w.size[child]-1):
                return None
            last = ()
            if child:
                last = self.unfinished(i, v, data, w.at(child, w.size[child]-1), len(row)-1-i)
                if last is None:
                    return None
                self.last[i, v] = last
                hist = w.join(hist, w.letter(last))

            # A virtual J run may begin a new chunk or extend the last
            # one. Its reached thresholds are known from the elapsed tail.
            if (i, v) in ends and ends[i, v].tag:
                c = ends[i, v]
                term = child_piece(w.at(text, w.size[text]-1), c)
                child = self.chunks.read(w.join(pieces, w.letter(term)))
                if child is None:
                    return None
                if c.first:
                    last = ()
                else:
                    hist = w.slice(hist, 0, w.size[hist]-1)
                if c.tag >= 2:
                    starts.update((i, q) for q in range(max(2, len(last)+1), run[i]+1))
                if c.tag >= -1:
                    last = tuple(a+b for a, b in zip_longest(last, (1,)*run[i], fillvalue=0))
                hist = w.join(hist, w.letter(last))
            if image(hist, malformed) or not w.equal(image(child, first_two), image(hist, initial_counts)):
                return None
            self.full[i, v] = hist
            sampled = i in self.samples
            take[i-1, left_node(v, sampled), CENTER] = center
            key = i-1, left_node(parent(v), sampled), v.count(v[0])-1
            take[key], extra[key] = child, hist

        rest = [[] for _ in row]
        for key in give.keys() | take.keys():
            i, v, u = key
            a, b = give.get(key, 0), take.get(key, 0)
            hist = extra.get(key, 0)
            if v == nodes[i] and w.size[b] == w.size[a]+1:
                k = w.size[a]
                tail = w.at(b, k)
                if u != CENTER:
                    tail = raw(tail, sum(w.at(hist, k)))
                    hist = w.slice(hist, 0, k)
                rest[i].append((u, tail))
                b = w.slice(b, 0, k)
            if u == CENTER:
                if not w.equal(a, b):
                    return None
            elif (not w.equal(image(a, without_lengths), image(b, without_lengths))
                  or not w.equal(image(a, ordinary), image(hist, sum))):
                return None
        endings = {i: c._replace(block=tuple(sorted(rest[i]))) for (i, _), c in ends.items()}
        return endings, run, starts

    def target(self, i, v, q, source, u):
        return self.maps.image(self.full[i, v], at_threshold(q))


class Histograms(Movements):
    """Discover the movement, threshold and separate child histogram words."""

    verifier = Verify

    def literal(self, row):
        after, events = super().literal(row)
        for (i, v), h in self.verify.last.items():
            c = events.get((i, v, 0))
            if c is not None and child_head(c):
                events[i, v, -1] = h
        return after, events

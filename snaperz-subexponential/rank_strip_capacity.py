"""Literal marked paths and overlapping buffer readings for small packed laps."""

from collections import Counter, defaultdict
from functools import lru_cache
from typing import NamedTuple

from rank_gap_root import Event


class Visit(NamedTuple):
    vertex: Event
    start: int
    mass: int

    @property
    def width(self):
        return len(self.vertex.row)


class Band(NamedTuple):
    x: Visit
    z: Visit
    q: int
    side: str

    @property
    def label(self):
        return (self.x.vertex, self.z.vertex, self.q, self.x.mass.bit_length(), self.side)


def histories(layout, rows, marks, d, threshold):
    """Yield the last small type and ascending groups, once per marked output.

    rows[t] is the packed trajectory with rows[0] = rows[period].
    The path calculation works with thresholds down to 2. A threshold
    below 4**d need not supply excursions of length 4**d.
    """
    if not 1 <= d <= len(rows[0]) or threshold < 2:
        raise ValueError("invalid width or threshold")
    prefix = [0] * (layout.period + 1)
    for t in marks:
        if not 1 <= t <= layout.period:
            raise ValueError("mark outside lap")
        prefix[t] = 1
    for t in range(1, len(prefix)):
        prefix[t] += prefix[t - 1]

    def leaves(siblings, start, path):
        for v in siblings:
            end = start + layout.span[v]
            mass = prefix[end - 1] - prefix[start - 1]
            if mass:
                extended = (*path, Visit(v, start, mass))
                if layout.children[v]:
                    yield from leaves(layout.children[v], start, extended)
                else:
                    yield start, extended
            start = end

    @lru_cache(None)
    def positions(x, z):
        if x == z:
            return (0,)
        if len(x.row) > z.cut:
            return ()
        result = []
        offset = 0
        for child in layout.children[z]:
            result.extend(offset + i for i in positions(x, child))
            offset += layout.span[child]
        return tuple(result)

    @lru_cache(None)
    def ends(x, z, q):
        if x == z:
            return 0, 0
        start = layout.start[z]
        offsets = [
            i for i in positions(x, z) if rows[start + i][len(x.row)] == q
        ]
        return offsets[0], offsets[-1]

    for tick, path in leaves(layout.sinks, 1, ()):
        i = 0
        groups = []
        while path[i].mass >= threshold:
            z = path[i]
            i += 1
            while path[i].mass >= threshold and z.width - path[i].width < d:
                i += 1
            x = path[i - 1]
            q = rows[tick][x.width] if x.width < len(rows[0]) else len(rows[0])
            first, last = ends(x.vertex, z.vertex, q)
            pos = x.start - z.start
            side = "first" if pos == first else "last" if pos == last else "interior"
            groups.append(Band(x, z, q, side))
        yield tick, path[i].vertex, tuple(reversed(groups))


def classes(layout, rows, marks, d, threshold):
    """Group marked outputs by record, then by location tuple."""
    data = defaultdict(dict)
    for tick, y, groups in histories(layout, rows, marks, d, threshold):
        record = y, tuple(g.label for g in groups)
        choices = tuple(g.x.start - g.z.start for g in groups)
        _, ticks = data[record].setdefault(choices, (groups, []))
        ticks.append(tick)
    return dict(data)


def readings(paths, rows, h):
    """Tables indexed by window, higher choices and observed buffer row.

    Every table entry contains one representative per distinct window
    tuple. The second returned value gives multiplicities for each
    complete location tuple.
    """
    if h < 2:
        raise ValueError("need a window of length at least two")
    tables = defaultdict(dict)
    entries = defaultdict(list)
    for choices, (groups, _) in paths.items():
        for i in range(len(groups) - h + 1):
            j = i + h - 1
            l = next((k for k in range(i, j) if groups[k].side == "interior"), None)
            start = groups[l].x.start if l is not None else groups[j - 1].z.start
            b, u = groups[j - 1].z.width, groups[j].z.width
            key = i, choices[j + 1:], rows[start][b:u]
            tables[key][choices[i:j + 1]] = groups
            entries[choices].append(key)
    multiplicities = {
        x: tuple(len(tables[key]) for key in entries[x]) for x in paths
    }
    return dict(tables), multiplicities


def census(layout, rows, marks, d, threshold, h):
    """Count marks by their largest multiplicity and retain one witness."""
    counts = Counter()
    best = None
    size = 1
    for paths in classes(layout, rows, marks, d, threshold).values():
        tables, multiplicities = readings(paths, rows, h)
        for key, block in tables.items():
            if len(block) > size:
                best = key, block
                size = len(block)
        for choices, values in multiplicities.items():
            counts[max(values, default=1)] += len(paths[choices][1])
    return counts, best

"""Finite proof of the split language in rank-periodic-six.md."""

from collections import defaultdict, deque
from unittest import TestCase

# Peak mask of the input split to each stay. In the native sector a split
# at the middle stay is impossible by parity.
LETTERS = {0: "N", 1: "L", 4: "R", 5: "D"}
SITES = (0, 0, 0, 0, -1, -1, 0)


def starts(row=()):
    """Bounded initial suffix, stopped at an exterior or six followers."""
    if len(row) in (1, 3, 5, 6):
        yield row
    if len(row) == 6:
        return
    lo = row[-1] if row else 0
    i = len(row)+1
    if i % 2:
        # Even rank, paired with the predecessor. At phase zero a split
        # on this pair places it at an odd position.
        yield from starts((*row, lo))
        if lo % 2 == 0:
            yield from starts((*row, lo+1))
    else:
        for x in range(lo, i+1):
            yield from starts((*row, x))


def step(row, t):
    """Update all retained followers from the new Y at tick t."""
    left = SITES[t]
    if t == 5 and row[0] != -1:   # bottom J
        return
    if t == 6 and row[0] == -1:   # rise
        return
    out = []
    for i, old in enumerate(row, 1):
        if old < left:
            return
        if old >= left+2:
            if i % 2:
                return            # no F on an even rank
            new = old
        elif old == left+1:
            new = left
        elif i < len(row):
            new = old + (row[i] > old)
        else:
            if i == 6:
                yield (*out, old)  # free choice of an outside tie
            new = old+1
        if i % 2 and new != old and (t+old) % 2:
            return
        out.append(new)
        left = new
    yield tuple(out)


def graph():
    arcs = set()
    for start in starts():
        paths = {(start, 0)}
        for t in range(1, 7):
            following = set()
            for row, mask in paths:
                if t <= 3 and row[0] > 0:
                    mask |= 1 << (t-1)
                for end in step(row, t):
                    following.add((end, mask))
            paths = following
        for end, mask in paths:
            arcs.add((start, LETTERS[mask], end))
    return arcs


def after_one(arcs):
    dest = {t for _, _, t in arcs}
    return {(s, x, t) for s, x, t in arcs if s in dest}


# All states are initial and final. The four components give N*, D*,
# factors of repeated RL, and factors of arbitrary NRL/NRLRL blocks.
REFERENCE = (
    (0, "N", 0), (1, "D", 1),
    (2, "R", 3), (3, "L", 2),
    (4, "N", 5), (5, "R", 6), (6, "L", 4),
    (6, "L", 7), (7, "R", 8), (8, "L", 4),
)


def left(blocked):
    """Three predecessors R,V,X of Y. Prescribe the new left exterior."""
    xs = (0, 0, 0, -1, -1, -1) if blocked else (-2, -3, -2, -1, -1, -1)
    rs = (-1, -1, 0, -1, -1, -1) if blocked else (-2, -3, -3, -3, -2, -1)
    vs = tuple(min(x, y) for x, y in zip((-1, *xs), xs))
    return tuple(zip(rs, vs, xs))


def gate(x, l, r):
    if x > l:
        return x-(x == l+1)
    if x == l:
        return x+(x < r)
    raise ValueError("crossing")


def certify(arcs):
    choices = defaultdict(set)
    for s, x, t in REFERENCE:
        choices[s, x].add(t)
    outgoing = defaultdict(list)
    for s, x, t in arcs:
        outgoing[s].append((x, t))
    queue = deque((s, frozenset(range(9))) for s in outgoing)
    seen = set(queue)
    while queue:
        s, states = queue.popleft()
        for x, t in outgoing.get(s, ()):
            after = frozenset(v for u in states for v in choices[u, x])
            if not after:
                raise ValueError("unrecognized split sequence")
            if (t, after) not in seen:
                queue.append((t, after))
                seen.add((t, after))
    return len(seen)


class SplitTest(TestCase):
    def test_inclusion(self):
        arcs = graph()
        self.assertEqual(len(arcs), 102)
        interior = after_one(arcs)
        self.assertEqual(certify(interior), 122)
        with self.assertRaises(ValueError):
            certify(arcs)

    def test_cycles(self):
        arcs = after_one(graph())
        for letters, cycle in (
            ("N", ["000011"]),
            ("D", ["1"]),
            ("RL", ["001", "111"]),
            ("NRL", ["000014", "001333", "111333"]),
            ("NRLRL", ["000014", "001335", "111444", "001444", "111333"]),
        ):
            states = [tuple(map(int, row)) for row in cycle]
            for i, x in enumerate(letters):
                self.assertIn((states[i], x, states[(i+1) % len(states)]), arcs)

    def test_left(self):
        for blocked in (False, True):
            old = (-1, -1, -1)
            for t, new in enumerate(left(blocked), 1):
                l = min(old[0], new[0])
                for i, x in enumerate(old):
                    r = old[i+1] if i < 2 else SITES[t-1]
                    self.assertEqual(gate(x, l, r), new[i])
                    if i % 2 == 0:
                        self.assertLessEqual(x-l, 1)
                        if new[i] != x:
                            self.assertEqual((t+x) % 2, 0)
                    l = new[i]
                if t <= 3:
                    self.assertEqual(new[2] == 0, blocked)
                    for split in (0, 1):
                        good = gate(0, new[2], split) == 0
                        self.assertEqual(good, not (blocked and split))
                else:
                    z = -1 if t == 5 else 0
                    self.assertEqual(gate(SITES[t-1], new[2], z), SITES[t])
                old = new
            self.assertEqual(old, (-1, -1, -1))

    def test_encoding(self):
        for a in (0, 1):
            for b in (0, 1):
                right = "NRLRLNRL" if b else "NRLNRLRL"
                conflict = any(a and i == 3 and c != "N"
                               for i, c in enumerate(right))
                self.assertEqual(conflict, bool(a and b))

    def test_forbidden_shifts(self):
        labels = {c: mask for mask, c in LETTERS.items()}
        for q in (2, 4, 8, 16):
            # The left block begins on residue zero. Its bottom stays
            # are J in all peaks, and only the fourth top is blocked.
            a = [t == 5 or (j == 3 and t <= 3)
                 for j in range(8) for t in range(1, 7)]
            bits = [i % q == 1 for i in range(q*q)]
            b = [bool(labels[c] & (1 << t))
                 for bit in bits
                 for c in ("NRLRLNRL" if bit else "NRLNRLRL")
                 for t in range(6)]
            sample = [any(x and b[t+i] for i, x in enumerate(a))
                      for t in range(0, len(b), len(a))]
            self.assertEqual(sample, bits)

"""Recover the support_pairs markers from separate support and peak words.

The inputs describe the same packed lap, starting at its packed row.
Each function returns a grammar handle in the supplied Words table.
"""

from functools import cache

from additive_history import match


def project(w, root, function):
    """Apply a letter map to a compressed word."""
    @cache
    def visit(t):
        if not w.children[t]:
            return w.letter(function(w.value[t]))
        a, b = w.children[t]
        return w.join(visit(a), visit(b))

    return visit(root) if root else 0


def _records(w, root, empty, read, combine, emit):
    """Fold between separators after moving the time-zero letter to the end."""
    @cache
    def visit(t):
        if not w.children[t]:
            symbol = read(w.value[t])
            if symbol is None:
                return empty, 0, empty
            return None, 0, symbol
        x, y = w.children[t]
        prefix, middle, suffix = visit(x)
        first, rest, end = visit(y)
        if first is None:
            return prefix, middle, combine(suffix, end)
        seam = combine(suffix, first)
        if prefix is None:
            return seam, rest, end
        return prefix, w.join(w.join(middle, emit(seam)), rest), end

    if not root:
        raise ValueError("a lap needs a time-zero letter")
    rotated = w.join(w.slice(root, 1, w.size[root]), w.slice(root, 0, 1))
    prefix, middle, _ = visit(rotated)
    return w.join(emit(prefix), middle) if prefix is not None else 0


def peak_runs(w, root):
    """One (initial duration, multiple discharges, trailing O count) per S."""
    def read(x):
        return {"S": None, "R": (0, 0, 0), "T": (1, 1, 0), "O": (1, 0, 1)}[x]

    def combine(x, y):
        a, t, d = x
        b, u, e = y
        return a+b, t or u, e if u else d+e

    return _records(w, root, (0, 0, 0), read, combine, w.letter)


def left_runs(w, root):
    """Run lengths and overlap lengths on the (left, own) edge."""
    return _records(w, root, (0, 0), lambda x: (1, x[0]) if x[1] else None,
                    lambda x, y: (x[0]+y[0], x[1]+y[1]),
                    lambda x: w.letter(x) if x[0] else 0)


def right_runs(w, root):
    """Run lengths and penultimate discharge offsets on the (own, right) edge."""
    def read(x):
        if not x[0]:
            return None
        return 1, (0 if x[1] else 1), 0

    def combine(x, y):
        # Offsets are one-based, with zero for an absent discharge.
        n, last, prev = x
        m, end, before = y
        if not end:
            return n+m, last, prev
        return n+m, n+end, n+before if before else last

    def emit(x):
        n, last, prev = x
        if last != n:
            raise ValueError("a completed run must end at a discharge")
        return w.letter((n, prev)) if n else 0

    return _records(w, root, (0, 0, 0), read, combine, emit)


def _sum(w, a, b, c):
    result = match(w, a, b, c)
    if result.length != w.size[a]:
        raise ValueError("inconsistent run records")
    return result.triples


def from_tails(w, left, right, tails):
    """Recover (overlap, multiple discharges) from just the O-tail counts."""
    a = left_runs(w, left)
    b = right_runs(w, right)
    if not w.equal(project(w, a, lambda x: x[0]), project(w, b, lambda x: x[0])):
        raise ValueError("run lengths disagree")
    joint = _sum(w, project(w, b, lambda x: x[1]), tails,
                 project(w, a, lambda x: x[0]-x[1]))
    marked = _sum(w, project(w, a, lambda x: 2*x[1]),
                  project(w, joint, lambda x: 2*x[1]+int(x[0] > 0)),
                  project(w, b, lambda x: 2*(x[0]-x[1])+int(x[1] > 0)))
    return project(w, marked, lambda x: (x[0]//2, x[1] % 2))


def from_initial(w, left, right, initial):
    """Recover the same marks from (initial duration, multiple discharges)."""
    a = left_runs(w, left)
    b = right_runs(w, right)
    marked = _sum(w, project(w, a, lambda x: 2*x[1]),
                  project(w, initial, lambda x: 2*x[0]+x[1]),
                  project(w, b, lambda x: 2*x[0]+int(x[1] > 0)))
    return project(w, marked, lambda x: (x[0]//2, x[1] % 2))

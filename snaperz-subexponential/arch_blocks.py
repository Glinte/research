"""Count all periodic sweep states by particle blocks and height minima."""

from collections import Counter, defaultdict
from functools import cache

from particle_arch import heights, rotate


def _step(c, b):
    """Letter of the right particle and new height difference."""
    if c == "D" and b < 0 or c == "J" and b != -1:
        return
    d = b + (c == "U") - (c == "D")
    if d < 0:
        yield "D", 0
        yield "J", -1
    elif d == 0:
        yield "U", -1
    else:
        yield "F", d


def _window_targets(word):
    def visit(t, b, out):
        if t == len(word):
            yield out
        else:
            for a, d in _step(word[t], b):
                yield from visit(t+1, d, out+a)

    for b in range(-1, len(word)+2):
        yield from visit(0, b, "")


@cache
def windows(m):
    """All pairs of length m on a path from F^m to a word without J."""
    todo = ["F"*m]
    pred = {todo[0]: set()}
    for w in todo:
        for v in _window_targets(w):
            if v not in pred:
                pred[v] = set()
                todo.append(v)
            pred[v].add(w)
    ends = [w for w in pred if "J" not in w]
    yes = set(ends)
    rows = defaultdict(set)
    for v in ends:
        for w in pred[v]:
            rows[w].add(v)
            if w not in yes:
                yes.add(w)
                ends.append(w)
    return dict(rows)


def _representative(w):
    return min(rotate(w, t) for t, h in enumerate(heights(w)) if h == 1)


def successors(w, m=0):
    """All nonconstant, normalized targets and minimum increases 0 or 1.

    Different time shifts of the same word can give repeated targets.
    Prune partial pairs that cannot complete, using the last m-1 letters.
    """
    p = len(w)
    h = heights(w)
    if h[0] != 1:
        raise ValueError("start the input at its minimum")
    allowed = windows(m) if m else {}

    for first in (-1, 0):
        # Layers of the finite automaton before and after each letter.
        # Only the closure and having seen some D matter at the end.
        start = (first, False, "")
        level = {start}
        rows = []
        for t, c in enumerate(w):
            row = {}
            after = set()
            valid = allowed.get(w[t+1-m:t+1], ()) if t+1 >= m else ()
            for node in level:
                b, has_d, tail = node
                choices = []
                for a, b1 in _step(c, b):
                    v = tail+a
                    if m and t+1 >= m and v not in valid:
                        continue
                    target = (b1, has_d or a == "D", v[-(m-1):] if m > 1 else "")
                    choices.append((a, target))
                    after.add(target)
                if choices:
                    row[node] = choices
            rows.append(row)
            level = after
            if not level:
                break
        finish = {node for node in level if node[:2] == (first, True)}
        for row in reversed(rows):
            alive = set()
            for node, choices in row.items():
                row[node] = [(a, v) for a, v in choices if v in finish]
                if row[node]:
                    alive.add(node)
            finish = alive
        if start not in finish:
            continue
        pending = [(start, "")]
        while pending:
            node, out = pending.pop()
            if len(out) == p:
                increase = 1-first-heights(out)[0]
                if increase not in (0, 1):
                    raise AssertionError("invalid minimum increment")
                yield _representative(out), increase
            else:
                pending.extend((target, out+a) for a, target in rows[len(out)][node])


def _filter(p):
    # The larger fixed window gives the 2.4^p bound. Short periods need
    # much less of this table. It depends only on m, never on the width.
    return 0 if p < 10 else 7 if p < 16 else 9 if p < 32 else 13


def blocks(p, n, m=None):
    """B[i][h] counts i-particle blocks ending h above the initial minimum."""
    if p < 1 or n < 0:
        raise ValueError("positive period and nonnegative width required")
    if m is None:
        m = _filter(p)
    if m < 0:
        raise ValueError("nonnegative window length required")
    out = [{}]
    rows = {}
    layer = {("F"*p, 0): 1}
    for size in range(1, n+1):
        next_layer = Counter()
        ends = Counter()
        for (w, height), paths in layer.items():
            if "J" not in w:
                ends[height] += paths
            if size == n:
                continue
            if w not in rows:
                rows[w] = Counter(successors(w, m))
            for (v, shift), mult in rows[w].items():
                next_layer[v, height+shift] += paths*mult
        out.append(dict(ends))
        layer = next_layer
    return out


def _product(left, right, degree):
    result = [0]*(degree+1)
    for i, a in enumerate(left[:degree+1]):
        if a:
            for j, b in enumerate(right[:degree+1-i]):
                result[i+j] += a*b
    return result


def counts(block):
    """All, erodible, and silent fixed-state counts through the given width."""
    n = len(block)-1
    erodible = [1] + [row.get(0, 0) for row in block[1:]]
    silent = [1]
    total = [1]
    powers = [[1]]
    for i in range(1, n+1):
        for h in range(1, max(block[i], default=0)+1):
            if h == len(powers):
                powers.append(_product(powers[-1], total, i-1))
        value = sum(a*powers[h][i-j] for j in range(1, i+1) for h, a in block[j].items())
        total.append(value)
        silent.append(value - sum(silent[i-j]*erodible[j] for j in range(1, i+1)))
        powers[0].append(0)
        for h in range(1, len(powers)):
            powers[h].append(sum(powers[h-1][j]*total[i-j] for j in range(i+1)))
    return total, erodible, silent

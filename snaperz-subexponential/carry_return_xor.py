"""Odd-path phase diagrams with synchronized costs and translated XOR rows."""

from dataclasses import dataclass
from functools import cache
from typing import NamedTuple

from arithmetic_return_family import inverse_sweep
from carry_return_basis import Error, gate, path
from carry_return_union import Trial, default_tag
from snaperz import sweep


def conflict(start, end):
    """Find a branching letter with two common continuations priced differently."""
    @cache
    def bounds(u, v):
        if u is end:
            return 0, 0
        low = high = None
        for a in u.out.keys() & v.out.keys():
            for x, c in u.out[a].items():
                for y, d in v.out[a].items():
                    r = bounds(x, y)
                    if r is not None:
                        p, q = c-d+r[0], c-d+r[1]
                        low = p if low is None else min(low, p)
                        high = q if high is None else max(high, q)
        return None if low is None else (low, high)

    seen = {start}
    pending = [start]
    while pending:
        u = pending.pop()
        for a, arcs in u.out.items():
            previous = []
            for v, c in arcs.items():
                for w, d in previous:
                    r = bounds(v, w)
                    if r is not None and r != (d-c, d-c):
                        bounds.cache_clear()
                        return u, a
                previous.append((v, c))
                if v not in seen:
                    seen.add(v)
                    pending.append(v)
    bounds.cache_clear()
    return None


def arcs(u, reverse):
    return u.back if reverse else u.out


def emit(states, a, reverse=False):
    """Advance the set of nodes with odd path multiplicity."""
    if a is None:
        return states
    out = set()
    for u in states:
        out.symmetric_difference_update(arcs(u, reverse).get(a, {}))
    return frozenset(out)


def evaluate(start, end, word):
    active = frozenset([start])
    for a in word:
        active = emit(active, a)
    return path(start, end, word)[0] if end in active else None


def basis(vectors, excluded=None):
    """Greedy GF(2) basis, optionally forbidding one value of the second field."""
    rows = {}
    keep = []
    for i, (vec, label) in enumerate(vectors):
        if excluded is not None and label == excluded:
            continue
        while vec:
            pivot = vec.bit_length()
            if pivot not in rows:
                rows[pivot] = vec
                keep.append(i)
                break
            vec ^= rows[pivot]
    return keep


def avoid_one(vectors):
    """At most twice the rank, preserving cheapest bases after any exclusion."""
    chosen = basis(vectors)
    keep = set(chosen)
    for label in {vectors[i][1] for i in chosen}:
        keep.update(basis(vectors, label))
    return sorted(keep)


class Partial(NamedTuple):
    cost: int
    word: tuple
    sources: frozenset
    targets: frozenset
    difference: int


def retained(attempts, priced):
    """Use a tensor of source and target parities as the linear vector."""
    coords = {}
    rows = []
    attempts.sort(key=lambda x: x.cost)
    for entry in attempts:
        vec = 0
        targets = entry.targets if priced else entry.targets | {None}
        for s in entry.sources:
            for t in targets:
                vec |= 1 << coords.setdefault((s, t), len(coords))
        rows.append((vec, entry.difference))
    for i in avoid_one(rows) if priced else basis(rows):
        yield attempts[i]


def first_side(start, end, root, reverse, scanner=None):
    """Minimize the source price on a support mismatch or two odd unequal prices."""
    # All scans have the same one-symbol output delay. Some inverse
    # transitions read both automata from the right.
    backward = reverse and (scanner is None or scanner.backward)
    if backward:
        start, end = end, start
    active = frozenset([start])
    initial = Partial(0, (), active, active, 1 if reverse else -1)
    # A dummy target tests support. A real target tests a price difference.
    current = {(start, v, None, False): [initial] for v in (None, start)}
    for i in range(len(root)):
        next_layer = {}
        for (u, v, carrier, different), attempts in current.items():
            for entry in retained(attempts, v is not None):
                for a, options in arcs(u, backward).items():
                    if scanner is None:
                        c, b = gate(carrier, a, reverse)
                    else:
                        c, b = scanner.update(i, carrier, a, reverse)
                    mismatch = (a != root[-1-i if backward else i] if reverse
                                else i > 0 and b != root[i-1])
                    source = emit(entry.sources, a, backward)
                    target = emit(entry.targets, b, backward)
                    moves = {v: 0} if v is None or b is None else arcs(v, backward).get(b, {})
                    for w, d in moves.items():
                        for z, e in options.items():
                            key = z, w, c, different or mismatch
                            item = Partial(entry.cost+e, entry.word+(a,), source, target,
                                           entry.difference+d-e)
                            next_layer.setdefault(key, []).append(item)
        current = next_layer

    best = None
    for (_, v, carrier, different), attempts in current.items():
        if scanner is not None:
            carrier = scanner.flush(carrier)
        if not different and (reverse or carrier == root[-1]):
            continue
        for entry in attempts:
            if end not in entry.sources:
                continue
            cost = entry.cost+int(not reverse)
            if best is not None and best.phase <= cost:
                continue
            seen = end in emit(entry.targets, carrier, backward)
            if v is None:
                if seen:
                    continue
            else:
                d = arcs(v, backward).get(carrier, {}).get(end)
                if not seen or d is None or entry.difference+d == 0:
                    continue
            if reverse:
                y = entry.word[::-1] if backward else entry.word
            else:
                y = sweep(entry.word) if scanner is None else scanner.forward(entry.word)
            best = Error(cost, y, reverse)
    return best


def discrepancy(start, end, root, scanner=None):
    missing = first_side(start, end, root, False, scanner)
    excess = first_side(start, end, root, True, scanner)
    if missing is None or excess is not None and excess.phase <= missing.phase:
        return excess
    return missing


def terminal_parity(start, end):
    @cache
    def visit(u):
        return sum(a == 1 if v is end else visit(v)
                   for a, options in u.out.items() for v in options) % 2

    result = visit(start)
    visit.cache_clear()
    return result


@dataclass(frozen=True)
class Result:
    period: int
    epsilon: int
    pulses: int
    start: object
    end: object
    forced: frozenset
    trials: tuple

    def phase(self, word):
        return evaluate(self.start, self.end, word)


def cancel(t, x, phase):
    """Toggle a false prediction by copying a known minimum at its own price."""
    u = t.start
    for i, a in enumerate(x[:-1], 1):
        prefix = x[:i]
        if prefix in t.canonical:
            u = t.canonical[prefix]
            continue
        dest = t.pool.get((x[i:], t.tag(x, phase, i)))
        if dest is None or dest.birth >= phase or dest in u.out[a]:
            return False
        u.connect(a, dest, phase-u.birth)
        t.insertions += 1
        return True
    return False


def repair(t, error):
    """Correct one earliest discrepancy, returning a prefix only on a split."""
    x = error.word
    predicted = path(t.start, t.end, x)
    if error.excess and cancel(t, x, error.phase):
        return None
    if not error.excess and (predicted is None or predicted[0] == error.phase):
        return t.insert(x, error.phase)
    for i, v in enumerate(predicted[1][1:-1], 1):
        if v.prefix != x[:i]:
            return x[:i]
    raise AssertionError("an all-canonical prediction must be genuine")


def run(t, root):
    t.insert(root, 0)
    while True:
        collision = conflict(t.start, t.end)
        if collision is not None:
            u, a = collision
            return u.prefix+(a,)
        error = discrepancy(t.start, t.end, root)
        if error is None:
            return None
        split = repair(t, error)
        if split is not None:
            return split


def packed(n, tag=default_tag):
    """Obtain the period from the root predecessor, and visits modulo two."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    root = (n,)+(0,)*(n-1)
    forced = set()
    trials = []
    while True:
        t = Trial(forced, tag)
        split = run(t, root)
        trials.append((len(t.canonical)+1, t.insertions))
        if split is None:
            period = evaluate(t.start, t.end, inverse_sweep(root))+1
            epsilon = terminal_parity(t.start, t.end) if n > 1 else 0
            return Result(period, epsilon, (1+epsilon)*period-n+1,
                          t.start, t.end, frozenset(forced), tuple(trials))
        assert split not in forced
        forced.update(split[:i] for i in range(1, len(split)+1))

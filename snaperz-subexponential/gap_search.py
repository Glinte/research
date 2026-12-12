"""Synthesize a register clock for arbitrary gaps. See gap-search.md."""

from dataclasses import dataclass
from math import gcd

from gap_clock import DEAD, Clock, Layer, Weights
from snaperz import catalan_number


@dataclass(frozen=True)
class Profile:
    size: int
    zero: tuple
    one: tuple
    large: tuple


def _constraints(w, p, last, limit):
    """Connect table entries whose labels determine one another."""
    m = p.size if p else 1
    count = 2*m*(limit+1)
    links = [[] for _ in range(count)]
    killed = set()
    forced = {0, m, 2*m, 3*m}

    def var(b, k, s):
        return (2*b+k)*m+s-1 if s and b <= limit else None

    def link(i, j, d=0, e=0):
        # f_j = u^e f_i + d on live edges.
        if i is None or j is None:
            if i != j:
                killed.add(i if j is None else j)
            return
        links[i].append((j, d, e))
        links[j].append((i, w.sub(0, w.shift(d, -e)), -e))

    if p is None:
        for b in range(limit+1):
            link(2*b, 2*b+1)
    else:
        for x, y, d in p.large:
            for b in range(limit+1):
                link(var(b, 1, x), var(b, 0, y), w.shift(d, -b))
        for (x, f), (y, g) in zip(*p.zero):
            link(var(0, 1, x), var(0, 0, y), w.sub(f, g))
        for k in (0, 1):
            for (r, f), (s, g) in zip(p.one[k], p.zero[1-k]):
                d = w.sub(w.shift(f, 1), g)
                for b in range(1, limit+2):
                    link(var(b-1, 1-k, r), var(b, k, s), w.shift(d, -b))
    if last:
        for s in range(1, m+1):
            link(var(0, 0, s), var(1, 1, s), 1, -1)
            if s != 1:
                link(var(1, 0, s), var(0, 1, s), 1, 1)
            for b in range(2, limit+1):
                link(var(b, 0, s), var(b, 1, s), 1)

    # Above gap one, X_b[s] and Y_b[s] survive together. Discard
    # components that cannot touch either low letter.
    owner = {}
    groups = []
    for start in range(count):
        if start in owner:
            continue
        queue = [start]
        for i in queue:
            owner[i] = start
            neighbors = [j for j, _, _ in links[i]]
            if i >= 4*m:
                neighbors.append(i-m if (i // m) % 2 else i+m)
            for j in neighbors:
                if j not in owner:
                    owner[j] = start
                    queue.append(j)
        if (start >= 4*m or killed.intersection(queue)
                or (last and not forced.intersection(queue))):
            killed.update(queue)
    if killed & forced:
        return None

    # Collapse the equations with actual numerical offsets. The remaining
    # large-letter links will constrain a single partial bijection.
    visited = set(killed)
    for start in range(count):
        if start in visited:
            continue
        queue = [start]
        visited.add(start)
        offset = {start: (0, 0)}
        tests = []
        for i in queue:
            a, h = offset[i]
            for j, d, e in links[i]:
                new = (a+e, w.add(w.shift(h, e), d))
                if j not in visited:
                    offset[j] = new
                    visited.add(j)
                    queue.append(j)
                elif offset[j] != new:
                    tests.append((offset[j], new))
        root = start in (0, m)
        required = bool(forced.intersection(queue))
        if not last and root and any(i not in (0, m) for i in queue):
            return None

        def evaluate(form, f):
            a, h = form
            return w.add(w.shift(f, a), h)

        entries = []
        for f in range(1 if root else w.q):
            if any(evaluate(a, f) != evaluate(b, f) for a, b in tests):
                continue
            row = tuple((i, evaluate(form, f)) for i, form in offset.items())
            if any(i in (0, m) and h for i, h in row):
                continue
            entries.append((f, row))
        if required and not entries:
            return None
        groups.append((owner[start], tuple(queue), root, required, entries))
    # Visit all components with a low letter first. Each later one
    # then has a large-letter mate already assigned. At fixed choice
    # of partial bijection its entire label is forced.
    marked, order, index = set(), [], {}
    for j, (_, sites, *_rest) in enumerate(groups):
        if sites[0] < 4*m:
            order.append(j)
            marked.add(j)
        for i in sites:
            index[i] = j
    for j in order:
        for i in groups[j][1]:
            if i < 4*m:
                continue
            other = index[i-m if (i // m) % 2 else i+m]
            if other not in marked:
                order.append(other)
                marked.add(other)
    assert len(order) == len(groups)
    return [groups[j] for j in order], killed


def _distinct(w, cols, size):
    """Row signatures up to translation, keeping state 1 separate."""
    used, seen = set(), set()
    for s, line in enumerate(zip(*cols), 1):
        scaled = [(a, r, w.shift(f, a)) for a, (r, f) in enumerate(line) if r]
        if not scaled:
            return False
        used.update(r for a, r, f in scaled)
        if s != 1:
            key = tuple((a, r, w.sub(f, scaled[0][2])) for a, r, f in scaled)
            if key in seen:
                return False
            seen.add(key)
    return len(used) == size


def _rows(w, p, last, limit, cap):
    """Enumerate one consistent layer, fusing identical continuation problems."""
    if last:
        cap = 1
    m = p.size if p else 1
    analysis = _constraints(w, p, last, limit)
    if analysis is None:
        return
    groups, killed = analysis
    table = [None]*(2*m*(limit+1))
    for i in killed:
        table[i] = DEAD
    required = {g for g, sites, root, live, entries in groups if live}
    active = dict.fromkeys(required, True)
    forward, backward = {}, {}
    seen = set()

    def options(used, live, root, entries):
        if live is not True:
            yield used, 0, ()
        if live is False:
            return
        for f, row in entries:
            if root or last:
                yield used, 1, row
            else:
                for s in range(2, used+1):
                    yield used, s, row
                if used < cap and not f:
                    yield used+1, used+1, row

    def label(i, s, f, added):
        table[i] = (s, f)
        if last or not s or i < 4*m:
            return True
        k = (i // m) % 2
        mate = table[i-m if k else i+m]
        if mate is None:
            return True
        (x, a), (y, b) = (mate, (s, f)) if k else ((s, f), mate)
        d = w.sub(a, b)
        if x in forward:
            return forward[x] == (y, d)
        if y in backward:
            return False
        forward[x] = y, d
        backward[y] = x
        added.append((x, y))
        return True

    def assign(k, used):
        if k == len(groups):
            cols = tuple(tuple(table[i:i+m]) for i in range(0, len(table), m))
            x, y = cols[::2], cols[1::2]
            if not last and (not _distinct(w, x, used) or not _distinct(w, y, used)):
                return
            large = tuple(sorted((a, b, d) for a, (b, d) in forward.items()))
            profile = Profile(used, (x[0], y[0]), (x[1], y[1]), large)
            if profile not in seen:
                seen.add(profile)
                yield profile, Layer(x, y)
            return
        group, sites, root, _, entries = groups[k]
        live = active.get(group)
        for high, r, row in options(used, live, root, entries):
            active[group] = bool(r)
            added = []
            if not r:
                for i in sites:
                    table[i] = DEAD
            if all(label(i, r, f, added) for i, f in row):
                yield from assign(k+1, high)
            for a, b in added:
                del forward[a], backward[b]
            for i in sites:
                table[i] = None
        if live is None:
            del active[group]

    yield from assign(0, 1)


def search(n, weights, width, *, limits=None, ledger=None):
    """Find a clock, or prove none exists within the width and letter bounds."""
    if type(n) is not int or n < 2 or type(width) is not int or width < 1:
        raise ValueError('bad width')
    if limits is None:
        limits = (width,)*(n-1)
    limits = tuple(limits)
    if len(limits) != n-1 or any(type(a) is not int or a < 1 for a in limits):
        raise ValueError('bad letter limits')
    if ledger is None:
        ledger = {}
    ledger['sizes'] = [1]
    states = {None: ()}
    for i, bound in enumerate(limits, 1):
        next_rows = {}
        for prev, path in states.items():
            for p, row in _rows(weights, prev, i == n-1, bound, width):
                if i == n-1:
                    witness = Clock(weights, path+(row,))
                    return witness.verify(), witness
                next_rows.setdefault(p, path+(row,))
        states = next_rows
        ledger['sizes'].append(len(states))
        if not states:
            break
    return None


def count(n, width):
    """Use only the local compiler, a finite-field sum, and CRT."""
    if type(n) is not int or n < 1 or type(width) is not int or width < 1:
        raise ValueError('positive n and width required')
    if n == 1:
        return {'period': 1, 'epsilon': 0, 'pulses': 1}
    q = 1 << n.bit_length()
    parity = 0
    for u in range(1, q):
        w = Weights(q, u, binary=True)
        a = search(n, w, width)
        if a is None:
            return None
        parity ^= w.shift(a[0], 1-n)
    assert parity in (0, 1)
    residue, common, bound = 0, 1, catalan_number(n)
    for m in range(2, 2*n+2):
        div = gcd(common, m)
        factor = m // div
        if factor == 1:
            continue
        a = search(n, Weights(m), width)
        if a is None:
            continue
        j = ((a[0]-residue) // div) * pow(common // div, -1, factor)
        residue += common*(j % factor)
        common *= factor
        if common > bound:
            assert 0 < residue <= bound
            return {'period': residue, 'epsilon': parity, 'pulses': (1+parity)*residue-n+1}
    return None


def graph_audit(width, modulus):
    """Enumerate reachable subsets until repetition. For small fixed inputs."""
    if type(width) is not int or width < 1:
        raise ValueError('bad width')
    w = Weights(modulus)
    incoming = frozenset({None})
    seen, audit = {}, []
    while incoming not in seen:
        seen[incoming] = len(audit)
        outputs = set()
        nxt = set()
        for p in incoming:
            for _, row in _rows(w, p, True, width, width):
                # Incoming root register is zero. Read (4) at b=0,a=1.
                outputs.add(w.sub(1, w.sub(row.Y[0][0][1], w.shift(row.X[1][0][1], 1))))
                break
            nxt.update(z for z, _ in _rows(w, p, False, width, width))
        audit.append((len(incoming), tuple(sorted(outputs))))
        incoming = frozenset(nxt)
    start = seen[incoming]
    return start, len(audit)-start, tuple(audit)


if __name__ == '__main__':
    print(graph_audit(4, 2))

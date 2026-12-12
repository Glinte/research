"""Finite spatial transfer for queues that pass through a positive drive.

An edge adds one rank. Width-n returns correspond to length-n walks
from the all-zero free profile back to itself. Heights start at zero.
"""

from collections import Counter, defaultdict, deque

from controlled_peak import occupancies


def next_profiles(drive, h, req, cap):
    """Enumerate successor height profiles and exact join requirements."""
    p = len(drive)
    bounds = []
    for a, b in zip(h, req):
        lo = a+1 if b == 1 else 0
        hi = min(cap, a+(b != 0))
        if hi < lo:
            return
        bounds.append(range(lo, hi+1))
    pending = [((a,), ()) for a in bounds[0]]
    while pending:
        k, q = pending.pop()
        i = len(k)-1
        j = (i+1) % p
        old = h[i] if drive[i] else k[i]
        gap = 1+h[j]-old
        if gap < 0:
            continue
        if gap:
            options = ((old+(gap == 1), -1),)
        elif drive[i]:
            options = ((old-(k[-1] != h[i]+1), -1),)
        else:
            options = ((old-1, 0), (old, 1))
        for a, requirement in options:
            if a not in bounds[j]:
                continue
            if j:
                pending.append((k+(a,), q+(requirement,)))
            elif k[0] == a and min(k) == 0:
                yield k, q+(requirement,)


def native_edge(rank, old, new, sector):
    """Check time-zero positions of two consecutive particle ranks."""
    start = (rank-old) % 2 == sector
    gap = 1+old-new
    if not rank:
        return gap <= start
    return not start or gap == 0


def graph(drive, cap=None, sector=None):
    """Return the trimmed graph, origin, and raw reachable profile count.

    Optional sector is 0 for aligned pairs and 1 for staggered, at time
    zero only. The optional cap bounds all heights at all phases.
    """
    w = tuple(drive)
    if not w or any(a not in (0, 1) for a in w) or not any(w):
        raise ValueError("positive binary drive required")
    if sector not in (None, 0, 1) or cap is not None and (type(cap) is not int or cap < 0):
        raise ValueError("invalid sector or height cap")
    p = len(w)
    cap = min(cap, p-1) if cap is not None else p-1
    root = (0,)*p, (-1,)*p, None if sector is None else 0
    todo = deque([root])
    seen = {root}
    adj = defaultdict(list)
    rev = defaultdict(list)
    if 2*sum(w) > p:
        return {root: ()}, root, 1
    while todo:
        src = todo.popleft()
        h, req, parity = src
        for k, q in next_profiles(w, h, req, cap):
            if sector is not None and not native_edge(parity, h[0], k[0], sector):
                continue
            dst = k, q, None if sector is None else 1-parity
            if dst not in seen:
                seen.add(dst)
                todo.append(dst)
            adj[src].append(dst)
            rev[dst].append(src)
    good = {root}
    todo.append(root)
    while todo:
        for src in rev[todo.popleft()]:
            if src not in good:
                good.add(src)
                todo.append(src)
    return {s: tuple(t for t in adj[s] if t in good) for s in good}, root, len(seen)


def counts(g, root, limit):
    """Counts of time-zero queue states through the supplied width."""
    current = {root: 1}
    ans = [1]
    for _ in range(limit):
        new = Counter()
        for u, weight in current.items():
            for v in g[u]:
                new[v] += weight
        ans.append(new[root])
        current = new
    return ans


def words(g, root, width):
    """Decode closed walks of an exact positive width, for small checks."""
    if width <= 0:
        raise ValueError("positive width required")
    pending = [(root, ())]
    while pending:
        u, prefix = pending.pop()
        row = prefix+(len(prefix)-u[0][0],)
        if len(row) == width:
            if root in g[u]:
                yield occupancies(row)
            continue
        for v in g[u]:
            pending.append((v, row))


def necklaces(p):
    """One drive per rotation class. Nonprimitive words are included."""
    def extend(w, period):
        if 2*sum(w) > p:
            return
        if len(w) == p:
            if p % period == 0 and any(w):
                yield w
            return
        digit = w[-period]
        yield from extend(w+(digit,), period)
        if digit == 0:
            yield from extend(w+(1,), len(w)+1)

    if p >= 2:
        yield from extend((0,), 1)


def audit(p, cap=None):
    positive = reachable = loops = 0
    branching = []
    for w in necklaces(p):
        positive += 1
        g, root, raw = graph(w, cap=cap)
        reachable += raw
        loops += bool(g[root])
        if any(len(row) > 1 for row in g.values()):
            branching.append((''.join(map(str, w)), raw, len(g), sum(map(len, g.values()))))
    return p, positive, reachable, loops, branching


if __name__ == '__main__':
    for bound, last in ((None, 11), (3, 15)):
        print("height cap", bound)
        for t in range(2, last+1):
            print(*audit(t, bound))

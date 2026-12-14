"""Keep a bit only on collisions after the incoming transfer has been repaid."""


def tail(rows, site):
    """For a cyclic inverse lap return the bits W and the adjusted mass Q+W."""
    if not rows or not 1 <= site < len(rows[0]):
        raise ValueError("need a cyclic lap and an internal site")
    before = [sum(row[:site]) for row in rows]
    mass = before.copy()
    bits = [0] * len(rows)
    start = next((t for t, row in enumerate(rows) if not row[site]), None)
    if start is None:
        return bits, [p + 1 for p in before]

    size = len(rows)
    for offset in range(size):
        t = (start + offset) % size
        if not rows[t][site]:
            opening = before[t]
        else:
            if rows[t][site - 1] and before[t] >= opening:
                bits[t] = 1
            if not rows[(t + 1) % size][site]:
                closing = before[(t + 1) % size]
                u = t
                while rows[u][site]:
                    mass[u] = min(closing, max(opening, before[u])) + bits[u]
                    u = (u - 1) % size
    return bits, mass


def replay_clock(n, initial, direct, reflected):
    """Recover Q on these rows given W(t) and n extra W(-1-t) bits."""
    if not 0 <= initial <= n or len(reflected) < len(direct) + n:
        raise ValueError("invalid initial mass or missing reflection margin")
    runs = [0] * (len(reflected) + 1)
    for i in reversed(range(len(reflected))):
        if reflected[i]:
            runs[i] = 1 + runs[i + 1]

    values = [initial]
    for t, bit in enumerate(direct):
        q = values[-1]
        values.append(q + 1 if bit else q - runs[t + n - q])
    return values

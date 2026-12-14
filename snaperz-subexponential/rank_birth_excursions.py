"""Excursions of individual ranks in the inverse packed lap."""

from rank_birth_positive import episodes


def excursions(rows, site):
    """Yield (rank, first row, last row, visited a vacancy) in closing order."""
    n = len(rows[0])
    if not 1 <= site < n or rows[0][0] != n:
        raise ValueError("need a packed lap and an internal site")
    start = [None] * (n + 1)
    vacancy = -1
    before = n
    for t, row in enumerate(rows[1:] + rows[:1], 1):
        after = sum(row[:site])
        if after > before:
            assert after == before + 1
            yield after, start[after], t - 1, start[after] <= vacancy
        for rank in range(after + 1, before + 1):
            start[rank] = t
        if not row[site]:
            vacancy = t
        before = after


def peel(rows, site, choose):
    """Return Q, W and the time-reflected dual W for arbitrary peeling depths.

    choose(t, h, b) specifies how many excursions to erase at this birth.
    Its value need not agree with the choice at the reflected birth.
    """
    n = len(rows[0])
    if not 1 <= site < n or rows[0][0] != n:
        raise ValueError("need a packed lap and an internal site")
    q = [sum(x[:site]) for x in rows]
    bits = [0] * len(rows)
    reverse = [0] * len(rows)
    for t, e, h, b in episodes(rows, site):
        depth = choose(t, h, b)
        if not 1 <= depth <= min(h, b):
            raise ValueError("invalid number of excursions to erase")
        floor = q[t] - h + depth
        for v in range(t + 1, e + 1):
            q[v] = max(q[v], floor)
        for v in range(e + 1 - b + depth, e + 1):
            bits[v] = 1
        # The dual tail of this birth ends at -1-(t+n-Q[t]).
        for v in range(t + n - q[t], t + n - q[t] + h - depth):
            reverse[v % len(rows)] = 1
    return q, bits, reverse

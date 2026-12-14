"""Rank-by-rank extensions inside a connected prefix. See rank-gap-renew.md."""

from collections import Counter, defaultdict

from rank_cover import contacts
from rank_follower import follower


def profiles(rows, n, k):
    """The head split, then the unknown free-stay input bits at each rank."""
    b = len(rows[0])
    radius = len(rows)//2
    core = radius-(n-1)*k
    assert 2 <= b <= n and k > n and core >= k and len(rows) == 2*radius+1
    seen = 0
    for row in rows[radius-core:radius+core+1]:
        seen |= contacts(row)
    assert seen == (1 << b)-2
    head = bytes(x[1] > 0 for x in rows)
    codes = []
    for i in range(1, b-1):
        lo, hi = i*k, len(rows)-i*k+n
        codes.append(bytes(rows[j][i] < rows[j][i+1] for j in range(lo, hi-1)
                           if rows[j+1][i]-rows[j+1][i-1] >= 2))
    return head, tuple(codes)


def recover(head, codes, n, k):
    """Restore the central row. Compute each renewal schedule from the past."""
    y = [0]*len(head)
    split = head
    row = [0]
    for code in (*codes, None):
        result = follower(y, split, n)
        assert result is not None
        # The follower drops n+1 on the left. Keep n extra ticks on the right.
        block = result[k-n-1:len(result)-(k-n)]
        y, blocked = zip(*block, strict=True)
        y = list(y)
        row.append(y[(len(y)-n)//2])
        if code is None:
            break
        free = [j-1 for j in range(1, len(y)) if y[j-1] == y[j] and not blocked[j]]
        assert len(free) == len(code)
        bits = dict(zip(free, code, strict=True))
        restored = [None]*len(y)
        for j in reversed(range(len(y)-1)):
            if y[j+1] < y[j]:
                restored[j] = restored[j+1]
            elif y[j+1] > y[j]:
                restored[j] = 1
            else:
                restored[j] = bits.get(j, 0)
        split = restored[:-n]
        assert None not in split
        y = y[:-n]
    return tuple(row)


def branching(words, rank=2):
    """Return max fanout and all schedules supporting a complete binary tree."""
    groups = defaultdict(list)
    for word in words:
        if word:
            groups[word[0]].append(word[1:])
    if not groups:
        return 1, {()}
    fanout = len(groups)
    count = Counter()
    for block in groups.values():
        degree, schedules = branching(block, rank+1)
        fanout = max(fanout, degree)
        count.update(schedules)
    return fanout, set(count) | {(rank,)+s for s, hits in count.items() if hits >= 2}

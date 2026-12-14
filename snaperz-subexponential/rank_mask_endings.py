"""Replay a support strip given the end sites of selected incoming paths."""

from itertools import pairwise

from rank_mask_transport import witness


def end_words(rows, edge, radius, limit):
    """Return one last-site code per tick of a cyclic trajectory.

    A code d+1 means that the path entering at edge ends at site edge+d.
    Zero suppresses short paths and paths with d >= limit.
    """
    if not 0 < edge < len(rows[0]) or radius < 0:
        raise ValueError("invalid edge or radius")
    n, p = len(rows[0]), len(rows)
    codes = [0]*p
    for t, row in enumerate(rows):
        if row[edge] or row[edge-1] < 2:
            continue
        j, s = edge-1, t
        while j > edge-1-radius and s >= t-2*n:
            prev = rows[(s-1) % p]
            if not prev[j]:
                j -= 1
            elif not prev[j+1]:
                break
            s -= 1
        if j != edge-1-radius:
            continue
        j, s = edge, t+1
        while j < edge+limit:
            x = rows[s % p]
            if j+1 == n or not x[j+1]:
                if x[j] == 1:
                    if j >= edge+radius:
                        codes[t] = j-edge+1
                    break
                j += 1
            s += 1
            if s > t+2*n:
                raise ValueError("path exceeded the lifetime bound")
    return codes


def _fill(masks, terminal, lo, hi):
    """Fill [lo,hi] from one row of final support bits and nearby masks."""
    out = [None]*(len(masks)-2)
    out[-1] = terminal
    for i in range(len(out)-2, -1, -1):
        bits = 0
        for j in range(lo, hi+1):
            if (witness(*masks[i:i+3], j) or
                    ((out[i+1] >> j) & 1 and not witness(*masks[i:i+3], j-1))):
                bits |= 1 << j
        out[i] = bits
    return out


def _arrival(support, t, edge, radius, limit, code):
    """Return (known size,0) or (0,last occupied site).

    In the latter representation the path dies on a discharge at that site.
    """
    if code:
        return 0, edge+code-1
    j, s, gain = edge-1, t, 0
    while j > edge-1-radius:
        prev = support[s-1]
        if not (prev >> j) & 1:
            j -= 1
            gain -= 1
        elif (prev >> (j+1)) & 1:
            gain += 1 - ((prev >> (j-1)) & 1)
        else:
            return gain, 0  # began as a unit and loses one on entry
        s -= 1
    j, s = edge, t+1
    while j < edge+radius:
        if not (support[s] >> (j+1)) & 1:
            if not (support[s+1] >> (j+1)) & 1:
                return 0, j
            j += 1
        s += 1
    return 0, edge+limit


def replay(initial, edge, radius, limit, masks, terminal, codes, right):
    """Recover all collision bits edge through r, with r=edge+len(initial).

    Only masks on [edge-radius-3,edge+radius+1] with 2n+3 ticks on each
    side are passed in. The terminal support refers to the penultimate
    mask tick. The initial row and right mask start on the target interval.
    """
    r = edge+len(initial)
    if edge < radius+4 or limit < r-edge-1 or len(codes) != len(right):
        raise ValueError("inconsistent strip or codes")
    support = _fill(masks, terminal, edge-radius-1, edge+radius)
    extra = (len(support)-len(codes))//2
    piles = [(x, 0) for x in initial]
    out = []
    for k, (code, last) in enumerate(zip(codes, right)):
        t = k+extra
        left = (masks[t+1] >> edge) & 1
        hits = [left]
        hits.extend(int(any(a) and any(b)) for a, b in pairwise(piles))
        hits.append(last)
        out.append(sum(hit << (edge+j) for j, hit in enumerate(hits)))
        new = [(0, 0)]*len(initial)
        for j, (size, stop) in enumerate(piles):
            if not (size or stop):
                continue
            if hits[j+1]:
                new[j] = (0, stop) if stop else (size+1-hits[j], 0)
            else:
                new[j] = (1-hits[j], 0)
                if edge+j+1 < r:
                    if stop > edge+j:
                        new[j+1] = (0, stop)
                    elif size > 1:
                        new[j+1] = (size-1, 0)
        if not any(piles[0]) and (support[t+1] >> edge) & 1:
            new[0] = _arrival(support, t, edge, radius, limit, code)
        piles = new
    return out

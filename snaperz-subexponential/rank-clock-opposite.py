"""Verify the opposite-mask scans and both local disagreement cases."""

from itertools import product

from snaperz import sweep


def allowed(v, b, h):
    if b == h == 1 and not any(v):
        return True
    return (
        b"\0\0" not in v
        and (h > 1 or not v.startswith(b"\0"))
        and (b > 1 or not v.endswith(b"\0"))
    )


def local_cases():
    """Include blocks allowed by the local rules alone, with two trailing zeros."""
    tails = set()
    continuations = 0
    for gap in range(1, 10):
        for b in range(1, 5):
            by_input = [[], []]
            for h in range(1, 6):
                for a in range(gap):
                    for bits in product(range(2), repeat=a):
                        v = bytes(bits)
                        if allowed(v, b, h):
                            u = v[0] if a else b > 1
                            word = bytes(gap - a + 1) + b"\1" * (h - 1) + v + b"\0\0"
                            tails.add(word[gap:])
                            by_input[u].append((word, a, h))
            for word, a, h in by_input[1]:
                for other, c, k in by_input[0]:
                    shifted = b"\0" + other
                    if word.startswith(shifted) or shifted.startswith(word):
                        assert a == 0 and c == 1 and b > 1 and h == k > 1
                        assert word[-3] == 1 and other[-3] == 0
                        continuations += 1

    starts = 0
    for word, other in product(tails, repeat=2):
        if len(other) > len(word) and other.startswith(word):
            assert len(other) == len(word) + 1
            assert word[-3] == 1 and other[-3] == 0
            starts += 1
    assert starts and continuations
    return starts, continuations


def recover(n, j, left, opposite):
    """Try h at each start, given just the two masks and packed boundaries."""
    period = len(left)
    starts = [t for t in range(period) if left[t] and not left[t - 1]]
    previous = left.rindex(1) - period
    # d, preceding right bit, h list
    paths = [(0, None, ())]
    branches = 0
    for s in starts:
        e = s
        while e + 1 < period and left[e + 1]:
            e += 1
        b = e - s + 1
        new = []
        for d, incoming, heights in paths:
            p = s + d
            f = previous + d
            for h in range(1, n - j - d + 1):
                end = p + h - 1
                if end >= period or d + h < b:
                    continue
                if opposite[(end + 1) % period] or opposite[(end + 2) % period]:
                    continue
                # All hits on the first reflected run follow the packed root.
                hit = opposite.find(b"\1", max(f + 1, 0), end + 1)
                if hit == -1:
                    if h != 1:
                        continue
                    u = b > 1
                else:
                    r = hit - 1
                    if not f + 2 <= r <= p:
                        continue
                    v = opposite[r + h : end + 1]
                    if opposite[hit : r + h] != b"\1" * (h - 1) or not allowed(v, b, h):
                        continue
                    u = v[0] if v else b > 1
                if incoming is None or u == incoming:
                    new.append((d + h - b, opposite[end], heights + (h,)))
        assert 1 <= len(new) <= 2
        if len(new) == 2:
            branches += 1
            low, high = sorted(new)
            assert high[0] == low[0] + 1 and low[1] == 1 and high[1] == 0
        paths = new
        previous = e
    (heights,) = [hs for d, _, hs in paths if not d]

    right = bytearray(period)
    d = 0
    previous = left.rindex(1) - period
    for s, h in zip(starts, heights):
        seen = False
        for t in range(previous + 1, s):
            seen |= opposite[(t + d + 1) % period]
            right[t] = seen and opposite[(t + d + h) % period]
        d += h
        previous = s - 1
        while previous + 1 < period and left[previous + 1]:
            previous += 1
            right[previous] = left[(previous + 1) % period]
            d -= 1
    return dict(zip(starts, heights)), right, branches


def even(n, j, left, opposite):
    period = len(left)
    marked = bytes(bit and (j + t) % 2 for t, bit in enumerate(opposite))
    visible = bytes(
        marked[t - 1] or marked[t] or marked[(t + 1) % period] for t in range(period)
    )
    delay = []
    support = []
    heights = {}
    d = 0
    for t, bit in enumerate(left):
        delay.append(d)
        p = t + d
        support.append(bit or visible[p])
        if bit and not left[t - 1]:
            h = max(1, visible.index(0, p) - p)
            heights[t] = h
            d += h
        d -= bit
    assert d == 0
    h = 0
    for t in reversed(range(period)):
        if not support[t]:
            h = 0
        h = heights.get(t, h)
        delay[t] += h
    reflected = bytearray()
    for t, bit in enumerate(left):
        change = delay[(t + 1) % period] - delay[t]
        assert bit == (change == -1)
        if not bit:
            reflected.extend(b"\0" + b"\1" * change)
    return heights, support, reflected


def check(n):
    rows = [(n,) + (0,) * (n - 1)]
    while (x := sweep(rows[-1])) != rows[0]:
        rows.append(x)
    rows = rows[:1] + rows[:0:-1]
    left = bytes(bool(x[1]) for x in rows)
    count = branches = 0
    for j in range(1, n):
        right = bytes(j + 1 < n and x[j] > 0 and x[j + 1] > 0 for x in rows)
        opposite = right[:1] + right[:0:-1]
        heights, got, trials = recover(n, j, left, opposite)
        assert got == right
        for s, h in heights.items():
            g = s
            while rows[g - 1][j]:
                g -= 1
            assert h == rows[g][j]
        if n % 2 == 0:
            measured, support, reflected = even(n, j, left, opposite)
            assert measured == heights
            assert support == [bool(x[j]) for x in rows]
            assert reflected == left[:1] + left[:0:-1]
        left = right
        count += len(heights)
        branches += trials
    return count, branches


if __name__ == "__main__":
    print("Local disagreements and continuations", *local_cases())
    sample = [check(n) for n in range(2, 31)]
    print("Packed episodes and ambiguous prefixes", *map(sum, zip(*sample)))

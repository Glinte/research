"""Check exchanges across a three-site strip and all inward schedules."""

from itertools import combinations

from snaperz import sweep


def lap(n):
    rows = [(n,) + (0,) * (n-1)]
    while (row := sweep(rows[-1])) != rows[0]:
        rows.append(row)
    return rows[:1] + rows[:0:-1]


def mask(rows, j):
    return bytes(x[j-1] > 0 and x[j] > 0 for x in rows)


def splice():
    rows = lap(22)
    l, j, r = 7, 9, 10
    t, shift, donor = 374, 4, 672
    left, middle, right = (rows[z:z+12] for z in (t, donor, t+shift))

    def cut(row, i):
        return sum(row[:i]), row[i] > 0

    joined = []
    for a, b, c in zip(left, middle, right, strict=True):
        assert cut(a, l) == cut(b, l)
        assert cut(b, r) == cut(c, r)
        joined.append(a[:l] + b[l:r] + c[r:])
    assert left[0][l:r] == middle[0][l:r] == right[0][l:r]
    assert [sweep(x) for x in joined[1:]] == joined[:-1]
    assert joined[0] not in rows
    assert mask(joined, j) == mask(middle, j)
    words = [mask(part, j) for part in (left, joined, right)]
    assert len(set(words)) == 3
    print("strip", *("".join(map(str, w)) for w in words))


def schedules(n, b):
    rows = lap(n)
    p = len(rows)
    k = min(p, 4*n)
    masks = {i: 3 * mask(rows, i) for i in range(1, b+1)}
    comparisons = 0
    largest = []
    for j in range(1, b+1):
        m = n-j
        assert p+k+m <= 3*p
        classes = {}
        for t in range(p-k+1):
            reflected = (1-t-k-m) % p
            key = rows[t][:b], rows[reflected][:b]
            word = masks[j][t:t+k]
            classes.setdefault(key, {})[word] = (t, reflected)
        largest.append(max(map(len, classes.values())))
        for group in classes.values():
            for (a, c), (d, e) in combinations(group.values(), 2):
                comparisons += 1
                u = matchable(masks, j, b, a, d, k)
                v = matchable(masks, j, b, c, e, k+m)
                assert u + v < k+m
                f, g = k, k+m
                for i in range(j, b+1):
                    forward = first(masks[i], a, d, k)
                    reverse = first(masks[i], c, e, k+m)
                    assert forward < f and reverse < g
                    assert forward + reverse <= k+m-1-2*(i-j)
                    f, g = forward, reverse
    print("width", n, "prefix", b, "pairs", comparisons, "largest classes", largest)


def matchable(masks, low, high, a, b, size):
    # Of all matching schedules the largest available next edge
    # leaves every continuation possible on a smaller edge.
    for t in range(size):
        while high >= low and masks[high][a+t] != masks[high][b+t]:
            high -= 1
        if high < low:
            return t
    return size


def first(word, a, b, size):
    return next(t for t in range(size) if word[a+t] != word[b+t])


if __name__ == "__main__":
    splice()
    for width in (16, 21, 22, 27, 28):
        schedules(width, 8)

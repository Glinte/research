"""Measure the interval neighborhood condition on literal paired gaps."""

from argparse import ArgumentParser

from paired_layers import masks, step


def gaps(n, limit):
    m = n//2
    root = word = (1 << m)-1
    schedule = masks(m)
    result = [[] for _ in range(m-1)]
    for t in range(limit):
        phase = (m-1+t) % 2
        h = [j+(j-phase) % 2 for j in range(3*m) if word >> j & 1]
        for j in range(m-1):
            result[j].append((h[j+1]-h[j])//2)
        word = step(word, schedule[phase])
        if t % 2 and word == root:
            return result
    raise ValueError('cap reached before a full lap')


def names(x, radius):
    size = 1
    q = x
    while size < 2*radius+1:
        d = min(size, 2*radius+1-size)
        table = {}
        q = [table.setdefault((a, b), len(table)) for a, b in zip(q, q[d:]+q[:d])]
        size += d
    return q[-radius:] + q[:-radius]


def pieces(x, y, radius):
    # Link times with the same left context or the same right context.
    masks = [(1 << (a == 1)) | (4 << (b == 0)) for a, b in zip(x, y)]
    parent = list(range(len(x)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    if 2*radius >= len(x):
        return 1
    labels = [names(x, radius), names(y, radius)]
    seen = [{}, {}]
    count, i = 1, radius
    while i < len(x)-radius:
        for side in (0, 1):
            j = seen[side].setdefault(labels[side][i], i)
            a, b = find(i), find(j)
            if a != b:
                parent[a] = b
                masks[b] |= masks[a]
        if masks[find(i)] == 15:
            # Adding position i+radius completed the conflicting edge.
            # Start the next piece there and skip its left margin.
            count += 1
            seen = [{}, {}]
            if not radius:
                # The conflict center is the new first position.
                parent[i] = i
                masks[i] = (1 << (x[i] == 1)) | (4 << (y[i] == 0))
            i += 2*radius
        else:
            i += 1
    return count


def least_radius(x, y):
    lo, hi = -1, 0
    while pieces(x, y, hi) > 1:
        lo, hi = hi, min(2*hi+1, len(x)//2)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if pieces(x, y, mid) == 1:
            hi = mid
        else:
            lo = mid
    return hi


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('widths', type=int, nargs='+')
    parser.add_argument('--cap', type=int, default=200000)
    args = parser.parse_args()
    for n in args.widths:
        if n < 6 or n % 2:
            parser.error('expected even widths of at least six')
        g = gaps(n, args.cap)
        radii = [least_radius(x, y) for x, y in zip(g, g[1:])]
        intervals = [pieces(x, y, n) for x, y in zip(g, g[1:])]
        print(n, len(g[0]), max(radii), max(intervals), *radii, flush=True)

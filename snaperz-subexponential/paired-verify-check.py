"""Check the incompatible gap copies in paired-verify.md by direct tape updates."""

from paired_gap import Record
from paired_layers import masks, step


def records(sites, phase, count):
    """Start one row before the first record, with the supplied bond parity."""
    m = len(sites)
    schedule = masks(m)
    word = sum(1 << s for s in sites)
    heights = []
    gaps = []
    for k in range(count + 2):
        p = (phase + k) % 2
        sites = [s for s in range(3*m) if word >> s & 1]
        assert len(sites) == m and all(s <= 3*j for j, s in enumerate(sites))
        h = [s + (s-p) % 2 for s in sites]
        heights.append(h)
        gaps.append([-1] + [(y-x)//2 for x, y in zip(h, h[1:])])
        word = step(word, schedule[p])

    def record(k, j):
        g = gaps[k][j]
        free = 0 if g == 1 else heights[k-1][j] - heights[k][j]
        return Record(gaps[k-1][j], g, gaps[k+1][j], free)

    return tuple(tuple(record(k, j) for k in range(1, count+1)) for j in range(m))


def rectangle(target, left, right, corner):
    # The proposal copies the whole left side at one offset and the
    # last gap at another. The discarded sides give the third true box.
    assert left[-1] == corner[-1]
    assert right[:-1] == corner[:-1]
    proposal = left[:-1] + right[-1:]
    assert proposal[:-2] == target[:-2]
    for x, y in zip(target[-2:], proposal[-2:]):
        assert x[:-1] == y[:-1]
        assert x[-1]._replace(after=y[-1].after) == y[-1]
    assert [w[-1].after for w in target[-2:]] == [2, 0]
    assert [w[-1].after for w in proposal[-2:]] == [1, 1]


def packed():
    # m=8 and the phase just before the packed root is zero.
    words = records(range(8), 0, 395)

    def box(t):
        return tuple(w[t-6:t+1] for w in words)

    rectangle(box(394), box(296), box(90), box(292))


def arbitrary(length):
    height = 3*(length+3)-2

    def box(start, end):
        sites = [0, 1, start] + [6+2*k for k in range(length+1)] + [end]
        return records(sites, 0, length+1)

    rectangle(box(4, height+2), box(4, height+1),
              box(2, height+2), box(2, height+1))


if __name__ == '__main__':
    packed()
    for length in range(2, 101):
        arbitrary(length)
    print("Gap copy obstruction checked on the width-16 lap and at lengths 2..100.")

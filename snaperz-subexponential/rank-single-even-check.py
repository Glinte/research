"""Check both episode decoders on even packed laps. See rank-single-even.md."""

import argparse
from itertools import groupby

from idle_history import Event, Tail, step


def trace(n):
    tails = tuple(Tail(n if i == 0 else 0) for i in range(n))
    rows, data = [], {}
    while True:
        rows.append(tuple(t.x for t in tails))
        tails, events = step(tails)
        for key, event in events.items():
            data.setdefault(key, []).append(event)
        if tails[0].x == n:
            return rows, data


def runs(bits):
    offset = 0
    for bit, group in groupby(bits):
        stop = offset + len(list(group))
        if bit:
            yield offset, stop
        offset = stop


def marks(s, b, c):
    mark = bytearray(len(s))
    for start, stop in runs(s):
        h = b.index(1, start, stop)
        if stop == start+1 or (h > start and all(c[start:stop-1])):
            mark[h] = 1
    return mark


def decode(j, c, mark):
    size = len(c)
    s = bytearray(size)
    for t in range(size):
        if (j+t) % 2:
            s[t] = c[t]
        else:
            s[t] = c[t-1] or c[(t+1) % size] or (mark[t] and not c[t])
    right = bytearray(size+1)
    for t in reversed(range(size)):
        right[t] = c[t] if s[t] else right[t+1]
    events = []
    for t in range(size):
        if not c[t]:
            events.append(Event(s[t], s[(t+1) % size], right[t+1] if not s[t] else 0,
                                int(bool(c[t-1])), int(bool(s[t] and right[t+1]))))

    # Each entry gives the first through next-to-last gains and the
    # final preceding C length. Save f separately even for a sole drop.
    groups, first = [], []
    for start, stop in runs(s):
        prev, lengths = start, []
        for t in range(start, stop):
            if not c[t]:
                lengths.append(t-prev)
                prev = t+1
        gamma = lengths.pop()
        groups.append((lengths, gamma))
        if lengths:
            first.append(lengths[0])
        else:
            h = mark.find(1, start, stop)
            first.append(0 if h < 0 else h-start)

    timings = []
    for (middle, gamma), last in zip(groups, reversed(first)):
        timings.extend((0, value, 1) for value in middle)
        timings.append((1, last, gamma+1-last))
    return events, timings


def check(n):
    rows, data = trace(n)
    size = len(rows)
    count = [0]*5
    previous_mark = bytearray(size)
    for j in range(1, n):
        s = bytearray(row[j] > 0 for row in rows)
        b = bytearray(row[j-1]*row[j] > 0 for row in rows)
        c = bytearray(j+1 < n and row[j]*row[j+1] > 0 for row in rows)
        mark = marks(s, b, c)
        # Test superposition even when both neighbors mark the same edge.
        starts = bytearray(hit and hit_c for hit, hit_c in zip(mark, c))
        joint = bytearray(x or y for x, y in zip(previous_mark, starts))
        observed = bytearray(v and b[t] and not b[t-1] for t, v in enumerate(joint))
        assert observed == starts
        assert bytearray(v and not w for v, w in zip(joint, observed)) == previous_mark
        previous_mark = mark
        events, timings = decode(j, c, mark)
        actual = [v for v in data[j, 0] if not (v.occupied and v.right)]
        assert events == actual and timings == data[j, 1], (n, j)

        previous = -1
        episode = []
        for start, stop in runs(s):
            m = stop-start
            h = b.index(1, start, stop)
            a, d = h-start, stop-h
            e = c.count(0, start, stop)-1
            u = c[start]
            assert m % 2 == 1 and (not a or a % 2 == 1)
            assert (m > 1) == (d > 1) == bool(e or u) == bool(c[stop-2])
            assert (j+start) % 2 == 0
            assert bool(e) == (d % 2 == 0 and not observed[h])
            assert c[start+1:stop:2] == bytes([1])*(m//2)
            episode.append((start-previous-1, e, u, a, d, rows[start][j]))
            previous = stop-1
            category = 0 if m == 1 else 1 if not e and not a else 2 if not e else 3 if e == 1 else 4
            count[category] += 1
        assert all((e, a, d) == (other[1], other[3], other[5])
                   for (_, e, _, a, d, _), other in zip(episode, reversed(episode)))

        # Reconstruct the event list independently of the marked mask.
        reduced = []
        for i, (z, e, u, *_) in enumerate(episode):
            reduced.extend(Event(0, int(k+1 == z), u, 0, 0) for k in range(z))
            reduced.extend(Event(1, 1, 0, int(bool(k or u)), 1) for k in range(e))
            reduced.append(Event(1, 0, 0, int(bool(e or u)), episode[(i+1) % len(episode)][2]))
        reduced.extend([Event(0, 0, 0, 0, 0)]*(size-previous-1))
        assert reduced == actual
    return [n, size, *count]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('widths', type=int, nargs='*')
    args = parser.parse_args()
    print('n period singleton sole_a0 sole_a+ e1 e2+')
    for width in args.widths or range(2, 27, 2):
        if width < 2 or width % 2:
            parser.error('expected positive even widths')
        print(*check(width))

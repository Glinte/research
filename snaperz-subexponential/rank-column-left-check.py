"""Finite check of the four composable 94-tick strips in rank-column-left.md."""

from itertools import product
from typing import NamedTuple

LENGTH = 94
TYPES = tuple(product((5, 9), (0, 1)))

# At site r>0 the right neighbor is empty here, plus one translated
# early discharge in the double case.
RIGHT_ZEROS = {
    1: (0, 24, 38, 42, 43, 44, 62, 63, 64, 92, 93),
    2: (23, 37, 41, 59, 61, 62, 63, 64, 65, 91),
    3: (22, 36, 40, 44, 58, 59, 60, 90, 91, 92),
    4: (21, 35, 39, 43, 57, 63, 89),
}


class Column(NamedTuple):
    prefix: list[int]
    pile: list[int]
    left: list[int]
    right: list[int]

    def support(self):
        return [int(x > 0) for x in self.pile]

    def outgoing(self):
        return [d+x-1 for d, x in zip(self.prefix, self.pile)]


def center(a, double):
    v = [1]*a
    if double:
        v[a//2] = 0
    episodes = [(13-a, 13-a, v), (2, 10, [1, 1, 1, 1, 0]),
                (2, 2, [0, 1, 1, 1, 0]), (10, 2, [0, 1, 1, 1, 1])]
    d, x, left, right = [], [], [], []
    height = 10
    for b, h, word in episodes:
        d.extend([height]*13)
        x.extend([0]*13)
        left.extend([1]+[0]*11+[1])
        right.extend([word[0]]*13)
        value = h
        height -= h
        for t, u in enumerate(word+[1]*(b-1)+[0]):
            l = int(t >= len(word))
            d.append(height)
            x.append(value)
            left.append(l)
            right.append(u)
            value = 1-l+value*u
            height += l
        assert value == 0
    assert height == 10 and len(d) == LENGTH
    return Column(d, x, left, right)


def predecessor(col):
    """Sparse choice for an incoming column. Only unit gaps require gains."""
    n = len(col.pile)
    y = [0]*n
    for start, x in enumerate(col.pile):
        if not x or col.pile[start-1]:
            continue
        y[start-1] = x+1
        end = start
        while col.pile[end % n]:
            end += 1
        after = col.pile[(end+1) % n]
        assert not after or col.left[start]
        for t in range(start, end):
            if col.left[t % n]:
                y[t % n] = 1+min(after, t-start)
        if not after:
            y[end % n] = 1
    right = col.support()
    left = []
    for t, z in enumerate(y):
        successor = y[(t+1) % n]
        left.append(1+z*right[t]-successor if z else int(bool(y[t-1] or successor)))
    return Column([d+1-z for d, z in zip(col.prefix, y)], y, left, right)


def successor(col, r, a, double):
    zeros = set(RIGHT_ZEROS[r])
    if double:
        zeros.add(13+a//2-r)
    n = len(col.pile)
    right = [int(t not in zeros) for t in range(n)]
    left = col.support()
    x = [0]*n
    start = col.right.index(0)
    for i in range(n):
        t = (start+i) % n
        x[(t+1) % n] = (1-left[t]+x[t]*right[t] if x[t]
                        else max(0, col.pile[t]-1))
    return Column(col.outgoing(), x, left, right)


def strip(a, double):
    data = {0: center(a, double)}
    for r in range(-1, -7, -1):
        data[r] = predecessor(data[r+1])
    for r in range(1, 5):
        data[r] = successor(data[r-1], r, a, double)
    return data


def check(r, col):
    n = len(col.pile)
    assert min(col.prefix) == min(col.outgoing()) == 0
    assert max(col.prefix) <= 45 and max(col.outgoing()) <= 45
    for t, x in enumerate(col.pile):
        d, l, u = col.prefix[t], col.left[t], col.right[t]
        assert l in (0, 1) and u in (0, 1) and x >= 0
        j = (t+1) % n
        y = col.pile[j]
        if x:
            assert y == 1-l+x*u
            assert not l or col.left[j]
        else:
            assert not y or l
            assert col.right[j] == u
        if not u:
            assert col.right[j] == int(x > 1)
        assert col.prefix[j]-d == (l if x else -y)
        if (r+t) % 2:
            assert x % 2 == l and (d-r-l) % 2 == 0
        else:
            assert (d-r) % 2 == 0 and (not x or (x % 2 and u))


def timing(col):
    """Also retain empty lengths on either side of the positive episode."""
    out = []
    for t, x in enumerate(col.pile):
        if not x or col.right[t]:
            continue
        c = p = 0
        while col.pile[t-p-1] and col.right[t-p-1]:
            c += 1-col.left[t-p-1]
            p += 1
        before = after = 0
        while not col.pile[t-p-1-before]:
            before += 1
        while not col.pile[(t+1+after) % len(col.pile)]:
            after += 1
        assert int(after > 0) == col.left[t]
        out.append((after, before, c, p, x-1))
    return out


def reflect(f):
    return [(v, l, c, q, p) for l, v, c, p, q in reversed(f)]


def join(a, b):
    return Column(*(x+y for x, y in zip(a, b)))


def main():
    data = {key: strip(*key) for key in TYPES}
    print('site   max_in  max_out   discharge_counts   rotation')
    for r in range(-6, 5):
        cols = [data[key][r] for key in TYPES]
        tags = [timing(col) for col in cols]
        if r == -6:
            # One more predecessor would have to send eight after
            # starting its overlap on an odd pile of size one.
            for col in cols:
                assert col.pile[42:44] == [0, 2] and col.pile[52:54] == [0, 8]
                assert col.left[43:52] == [0]+[1]*8
                assert all(col.pile[43:52]) and col.prefix[44] == 0
        for first, second in product(cols, repeat=2):
            col = join(first, second)
            check(r, col)
            assert timing(col) == timing(first)+timing(second)
        for key in TYPES:
            col = data[key][r]
            if r < 4:
                other = data[key][r+1]
                assert col.right == other.support() and col.support() == other.left
                assert col.outgoing() == other.prefix
                for t, x in enumerate(other.pile):
                    if not x:
                        assert other.pile[(t+1) % LENGTH] == max(0, col.pile[t]-1)

        # The same prefix moves to the end of each reflected tile.
        for offset in range(min(map(len, tags))+1):
            common = reflect(tags[0])[:offset]
            if all(word == reflect(word)[offset:]+common
                   and reflect(word)[:offset] == common for word in tags):
                break
        else:
            raise AssertionError(('no common reflection', r))
        print(f'{r:4} {max(max(c.prefix) for c in cols):8} '
              f'{max(max(c.outgoing()) for c in cols):8}   '
              f'{list(map(len, tags))!s:20} {offset:4}')

        for x, y in product(TYPES, repeat=2):
            a, b = data[x][r], data[y][r]
            if x[0] == y[0]:
                if r < 0:
                    assert a == b
                if r == 0:
                    assert a.prefix == b.prefix and a.left == b.left
            if not x[1] and not y[1]:
                if r > 0:
                    assert a == b
                if r == 0:
                    assert a.outgoing() == b.outgoing() and a.right == b.right


if __name__ == '__main__':
    main()

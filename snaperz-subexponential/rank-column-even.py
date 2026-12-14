"""Finite predecessor certificates and packed witnesses for rank-column-even.md."""

from typing import NamedTuple

from local_history import inverse


class Cut(NamedTuple):
    height: tuple
    support: tuple
    index: int
    start: int


def predecessors(cut):
    """Enumerate one column to the left, with free temporal endpoints."""
    d, s, j, start = cut
    assert len(d) == len(s)+1

    def extend(t, x):
        if t == len(s):
            yield Cut(tuple(v+1-y for v, y in zip(d, x)),
                      tuple(int(y > 0) for y in x[:-1]), 1-j, start)
            return
        y = x[-1]
        if d[t+1]-d[t] != (y > 0)-y*(1-s[t]):
            return
        # The preceding site is a right member exactly when j is a left member.
        right = (j+start+t) % 2
        if (d[t]+j) % 2 != int(not right and y > 0):
            return
        if right:
            options = (y*s[t]+int(y % 2 == 0),) if y else (0,)
        elif y:
            if not s[t] or not y % 2:
                return
            options = (y, y+1)
        else:
            options = range(d[t+1]+2)
        for z in options:
            if z <= d[t+1]+1:
                yield from extend(t+1, x+(z,))

    for first in range(d[0]+2):
        yield from extend(0, (first,))


def counts(cut, depth):
    frontier = {cut}
    sizes = []
    for _ in range(depth):
        # A true head has identically zero incoming height. Do not reject
        # a path just because the physical row could have ended here.
        assert all(any(c.height) for c in frontier)
        frontier = {p for c in frontier for p in predecessors(c)}
        sizes.append(len(frontier))
    return sizes


def pattern(heights, support, j, prior=False):
    return Cut(tuple(map(int, heights)), tuple(map(int, support)), j, j ^ prior)


def zero(a):
    return pattern('0'+'1'*a+'0', '1'+'0'*a, 1)


def following(a):
    return pattern('1'+'2'*a+'0', '1'+'0'*a, 0)


def preceding(a):
    return pattern('01'+'2'*a+'1', '11'+'0'*a, 0, prior=True)


def chain(seq):
    height, support = '', ''
    for a in seq[:-1]:
        b = 13-a
        height += '1'+'2'*a+'0'*b
        support += '1'+'0'*a+'1'*b
    return pattern(height+'1'+'2'*seq[-1]+'0', support+'1'+'0'*seq[-1], 0)


def certificates():
    for name, constructor, cases in (
        ('zero', zero, [(3, 2), (7, 4)]),
        ('following', following, [(1, 1), (5, 3), (9, 5)]),
        ('preceding', preceding, [(1, 2), (5, 4), (9, 6)]),
        ('chain', chain, [((3, 11), 7), ((11, 7), 5), ((11, 11), 5),
                          ((11, 3, 3), 7), ((11, 3, 7), 7)]),
    ):
        for value, depth in cases:
            sizes = counts(constructor(value), depth)
            assert sizes[-1] == 0
            print(name, value, *sizes)


def forced_gap():
    """Track the first preceding support through six columns of extension."""
    cut = pattern('2'+'3'*11+'0', '1'+'0'*11, 1)
    frontier = {(cut, ())}
    for _ in range(6):
        assert all(any(c.height) for c, _ in frontier)
        frontier = {(p, word or p.support) for c, word in frontier
                    for p in predecessors(c)}
        words = {word for _, word in frontier}
        print('gap', len(frontier), len(words))
    assert words == {tuple(map(int, '110001010001'))}


def episode(rows, j, t):
    """Read (height, a, b, preceding gap, following gap) from a true birth."""
    assert not rows[t-1][j] and rows[t][j]
    g = t-1
    while not rows[g][j]:
        g -= 1
    k = t
    while not rows[k][j-1]:
        k += 1
    end = k
    while rows[end][j]:
        end += 1
    after = end
    while not rows[after][j]:
        after += 1
    return sum(rows[t][:j])-j, k-t, end-k, t-1-g, after-end


def witnesses():
    # Only a prefix of each packed lap is needed.
    cases = [
        (16, 13, 97, (1, 5, 2, 7, 11)),
        (26, 23, 519, (1, 11, 2, 1, 1)),
        (36, 21, 15155, (1, 7, 6, 1, 1)),
        (36, 23, 5187, (1, 9, 4, 3, 3)),
        (36, 26, 10160, (0, 11, 2, 7, 7)),
        (40, 29, 15611, (1, 13, 4, 7, 1)),
        (42, 23, 13885, (1, 3, 10, 1, 1)),
    ]
    for n, j, t, expected in cases:
        row = (n,)+(0,)*(n-1)
        rows = [row]
        for _ in range(t+100):
            row = inverse(row)
            rows.append(row)
        actual = episode(rows, j, t)
        assert actual == expected, (n, j, t, actual)
        print('packed', n, j, t, *actual)


if __name__ == '__main__':
    certificates()
    forced_gap()
    witnesses()

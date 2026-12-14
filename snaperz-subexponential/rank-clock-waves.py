"""Check the two comparisons and all adaptive scan lengths on short laps."""

from itertools import combinations

from snaperz import sweep


class Lap:
    def __init__(self, n):
        self.n = n
        rows = [(n,) + (0,) * (n - 1)]
        while (row := sweep(rows[-1])) != rows[0]:
            rows.append(row)
        self.rows = rows[:1] + rows[:0:-1]
        self.p = len(rows)
        self.mass = [bytes(sum(x[:i]) for x in self.rows) for i in range(n)]
        self.mask = [
            bytes(x[i - 1] > 0 and x[i] > 0 for x in self.rows) for i in range(1, n)
        ]
        self.mask.insert(0, bytes(self.p))

    def key(self, left, right, t, length):
        return (
            self.mass[left][t - self.n : t + length + 1],
            self.rows[t][left:right],
            self.rows[-t - length][left:right],
        )

    def compare(self, t, u, target, right, length):
        def matchable(low, offsets, a, b):
            # Keeping the largest currently matching cut leaves every
            # continuation possible after any smaller matching cut.
            i = right
            for count, v in enumerate(offsets):
                while i >= low and self.mask[i][a + v] != self.mask[i][b + v]:
                    i -= 1
                if i < low:
                    return count
            return length

        # On the reflected scan advance in inverse time starting at -t-length.
        forward = range(length)
        backward = range(-length, 0)
        f, g = length, 0
        outer = []
        for i in range(target, right + 1):
            word = self.mask[i]
            first = next(v for v in forward if word[t + v] != word[u + v])
            last = next(-v for v in backward if word[-t + v] != word[-u + v])
            assert first < f and g < last
            f, g = first, last
            outer.append((f, g))

            ordinary = matchable(i, forward, t, u)
            reflected = matchable(i, backward, -t, -u)
            assert ordinary + reflected < length - 2 * (i - target)

        mass = self.mass[target]
        checked = False
        for w in range(length - self.n + 1):
            a, b = mass[t + w], mass[u + w]
            for h in range(min(a, b) + 1, max(a, b) + 1):
                v = w + self.n - h
                assert (a >= h) == (mass[-t - v] >= h)
                assert (b >= h) == (mass[-u - v] >= h)
                assert outer[0][0] < w <= v < outer[0][1]
                checked = True
        assert checked
        return outer

    def pairs(self, left, right):
        length = 2 * self.n
        total = 0
        for j in range(left + 1, right + 1):
            groups = {}
            for t in range(self.n, self.p - length):
                key = self.key(left, right, t, length)
                word = self.mass[j][t : t + length - self.n + 1]
                groups.setdefault(key, {}).setdefault(word, t)
            for group in groups.values():
                for t, u in combinations(group.values(), 2):
                    self.compare(t, u, j, right, length)
                    total += 1
        return total

    def twice(self, t, u, left, right, gap):
        length = 2 * self.n
        mass = self.mass[left]
        assert length < gap < u - t - length
        assert (
            mass[t - self.n : t + gap + length + 1]
            == mass[u - self.n : u + gap + length + 1]
        )
        for offset in (0, gap):
            a, b = t + offset, u + offset
            assert self.key(left, right, a, length) == self.key(left, right, b, length)
            result = self.compare(a, b, left + 1, right, length)
            print("width", self.n, "offset", offset, "first and last", result)


if __name__ == "__main__":
    for width in (16, 21, 22, 27, 28, 30, 32):
        lap = Lap(width)
        count = sum(
            lap.pairs(start, start + size)
            for size in (2, 3, 5)
            for start in range(0, width - size, 8)
        )
        print("width", width, "comparisons", count)
        if width == 28:
            lap.twice(3763, 5169, 16, 19, 770)
        if width == 32:
            lap.twice(1920, 2424, 16, 21, 82)

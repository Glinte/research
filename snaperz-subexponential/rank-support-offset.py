"""Check the scalar splice rule, then scan complete packed laps for legal delays."""

from collections import Counter

from snaperz import sweep


def lap(n):
    rows = [(n,)+(0,)*(n-1)]
    while (y := sweep(rows[-1])) != rows[0]:
        rows.append(y)
    return rows[:1]+rows[:0:-1]


class Site:
    def __init__(self, rows, j):
        self.rows = rows
        self.j = j
        n = len(rows[0])
        self.p = p = bytes(sum(row[:j]) for row in rows)
        self.r = r = bytes(sum(row[:j+1]) for row in rows)
        self.s = s = bytes(row[j] > 0 for row in rows)
        self.u = bytes(j+1 < n and row[j+1] > 0 for row in rows)
        common = [(v, v, False) for v in p]
        t = 0
        while t < len(s):
            if not s[t]:
                t += 1
                continue
            start = t
            visible = False
            while t < len(s) and s[t]:
                visible |= r[t] != r[(t+1) % len(s)]
                t += 1
            key = p[start-1], p[t % len(s)], visible and n % 2 == 0
            common[start:t] = [key]*(t-start)
        self.common = common

    def pile(self, t, v):
        return self.r[v] > self.p[t] if self.s[t] else self.r[v] == self.p[t]

    def step(self, t, v):
        if self.u[v]:
            return self.s[t] == self.s[v]
        return self.r[v+1] == self.p[t]+self.s[t]

    def direct(self, t, v):
        def join(a, b):
            left = self.rows[a][:self.j]
            right = self.rows[b][self.j+1:]
            z = len(self.rows[0])-sum(left)-sum(right)
            if z < 0 or bool(z) != self.s[a]:
                return None
            return left+(z,)+right

        x, y = join(t, v), join(t+1, v+1)
        return x is not None and y is not None and sweep(y) == x

    def check(self, totals):
        for t in range(len(self.p)-1):
            for v in range(len(self.p)-1):
                legal = self.pile(t, v) and self.pile(t+1, v+1) and self.step(t, v)
                assert legal == self.direct(t, v)
                totals["pairs"] += 1
                totals["legal"] += int(legal)
                totals["shifted support"] += int(legal and self.s[t] != self.s[v])

    def delays(self, k):
        size = len(self.p)
        score = [1]*(size-2*k+1)
        for shift in range(1, k//16+1):
            length = 0
            for t in range(size-shift-1, k//4-1, -1):
                v = t+shift
                if self.common[t] != self.common[v] or not self.pile(t, v):
                    length = 0
                    continue
                length = length+1 if length and self.step(t, v) else 1
                i = t-k//4
                if length >= 3*k//2 and i < len(score):
                    score[i] += 1

        def aperiodic(word, start):
            a, b = start+3*k//8, start+13*k//8
            return all(word[a:b-d] != word[a+d:b] for d in range(1, k//8+1))

        def witnessed(start):
            a, b = start+k//4, start+7*k//4
            exists = 1
            for shift in range(1, k//16+1):
                if self.common[a:b] != self.common[a+shift:b+shift]:
                    continue
                if not all(self.pile(t, t+shift) for t in range(a, b)):
                    continue
                if not all(self.step(t, t+shift) for t in range(a, b-1)):
                    continue
                assert all(self.direct(t, t+shift) for t in range(a, b-1))
                target = self.r[a+shift:b+shift], self.u[a+shift:b+shift]
                for pos in range(size-(b-a)+1):
                    end = pos+(b-a)
                    if self.p[pos:end] != self.p[a:b] or self.s[pos:end] != self.s[a:b]:
                        continue
                    if (self.r[pos:end], self.u[pos:end]) == target:
                        exists += 1
                        break
            return exists

        best = [1, 1, 1, 1]
        for i, count in enumerate(score):
            for j, (a, b) in enumerate(((self.s, self.u), (self.p, self.r))):
                if count > best[j+2] and aperiodic(a, i) and aperiodic(b, i):
                    best[j] = max(best[j], count)
                    best[j+2] = max(best[j+2], witnessed(i))
        return best


if __name__ == "__main__":
    totals = Counter()
    for n in range(2, 26):
        rows = lap(n)
        peak = [1]*4
        for j in range(1, n):
            site = Site(rows, j)
            if n <= 15:
                site.check(totals)
            k = 32
            while 2*k <= len(rows):
                peak = list(map(max, peak, site.delays(k)))
                k *= 2
        print(n, len(rows), *peak)
    print(dict(totals))

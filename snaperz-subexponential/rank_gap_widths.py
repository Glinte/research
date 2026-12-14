"""Prefix connection times and marks in packed gaps and two code families."""

from itertools import accumulate
from typing import NamedTuple

from period26_code import Program as Period26
from period64_code import Program as Period64
from rank_cover import contacts, step
from rank_gap_word import orbit_word


class Packed(NamedTuple):
    n: int
    cut: int
    start: int  # First ordinary output, counting from one.
    length: int
    width: int  # First component over the entire gap.


CASES = (
    Packed(39, 28, 99784, 6275, 11),
    Packed(43, 16, 137844, 435, 9),
    Packed(50, 16, 199264, 435, 24),
)


def isolate(case):
    """Check a genuine packed gap and return its isolated first-component lap."""
    n, c, start, length, m = case
    x = (0,)*n
    for _ in range(start-1):
        x = step(x)
        if not x[-1]:
            raise ValueError('past first lap')
    if not contacts(x) >> c & 1:
        raise ValueError('missing opening contact')
    seen = 0
    lap = []
    for _ in range(length):
        x = step(x)
        seen |= contacts(x)
        if seen >> c & 1 or seen >> (c+m) & 1:
            raise ValueError('unexpected contact')
        y = tuple(j-x[c] for j in x[c:c+m])
        if lap and step(lap[-1]) != y:
            raise ValueError('component is not autonomous')
        lap.append(y)
    if not contacts(step(x)) >> c & 1:
        raise ValueError('missing closing contact')
    if any(not seen >> i & 1 for i in range(c+1, c+m)):
        raise ValueError('disconnected component')
    p = lap.index(lap[0], 1)
    return lap[:p]


def ages(rows):
    """F[t][i-1] is the longest current free age on cuts inside prefix i."""
    p = len(rows)
    age = [0]*len(rows[0])
    out = []
    for t in range(-p, p):
        x = rows[t]
        for j in range(1, len(x)):
            age[j] = 0 if x[j]-x[j-1] <= 1 else age[j]+1
        if t >= 0:
            out.append(tuple(accumulate(age, max)))
    if max(map(max, out)) >= p:
        raise ValueError('a cut never meets')
    return out


def period(x):
    return next(d for d in range(1, len(x)+1) if x[d:]+x[:d] == x)


def spacing(width):
    """Furthest observable scale from (w-1) prior or later marks of width w."""
    def previous(text):
        hits = {}
        out = []
        for i, w in enumerate(text, 1):
            times = hits.setdefault(w, [])
            earlier = times[1-w] if w > 1 and len(times) >= w-1 else 0
            out.append(i-earlier)
            times.append(i)
        return out

    return list(map(max, previous(width), reversed(previous(reversed(width)))))


def observations(rows):
    """Return full letters, their widths and all prefix ages with head sizes."""
    z = orbit_word(rows[0])
    f = ages(rows)
    return z, list(map(len, z)), list(zip(f, (x.count(0) for x in rows)))


def radius(z, observation, length):
    """Least symmetric radius forcing equal central letters in a finite gap."""
    p = len(z)
    best = -1
    for shift in range(1, min(p, length)):
        for phase in range(p):
            if z[phase] == z[(phase+shift) % p]:
                continue
            # Among centers of this phase, choose the one nearest the middle.
            middle = (length-shift-1)//2
            j = phase+p*((middle-phase)//p)
            for i in (j, j+p):
                r = min(i, length-1-shift-i)
                if r <= best:
                    continue
                for d in range(min(p, r+1)):
                    if any(observation[t % p] != observation[(t+shift) % p]
                           for t in (i-d, i+d)):
                        r = d-1
                        break
                best = max(best, r)
    return best+1


def prefix(program):
    """Return particle positions through the fixed message prefix."""
    return [tuple(program.position(j, t) for j in range(1, program.message_end+1))
            for t in range(program.period)]


def continuation_ages(cls):
    """Bounds including the cut on entry to the next table, at every phase."""
    p = cls.period
    for before in '01':
        prev = cls.tables[before]
        offset = cls.blocks[before][1]
        tables = [cls.tables[b] for b in '01']
        if cls is Period64:
            tables.append(cls().ending)
        for table in tables:
            rows = [(prev[(t-offset) % p][-1]-len(prev[0]),)+table[t] for t in range(p)]
            yield [f[-1] for f in ages(rows)]


if __name__ == '__main__':
    for case in CASES:
        rows = isolate(case)
        z, width, full = observations(rows)
        head = [x.count(0) for x in rows]
        print(case, rows[0], len(rows), len(set(z)))
        for text in (width, head, list(zip(width, head)), full):
            print(period(text), radius(z, text, case.length))

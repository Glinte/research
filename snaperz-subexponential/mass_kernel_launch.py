"""First contact times and the last joining cut on stopped-basin rows."""

from collections import Counter
from typing import NamedTuple

from rank_cover import contacts, step


class Cover(NamedTuple):
    first: tuple
    before: int
    top: int

    @property
    def end(self):
        return max(self.first, default=0)

    @property
    def cut(self):
        """One-based rightmost last cut. A one-row cover uses zero."""
        end = self.end
        if not end:
            return 0
        return len(self.first)-self.first[::-1].index(end)


def orbit(start):
    """Return one isolated rank lap in increasing ordinary time."""
    rows = [start]
    x = step(start)
    while x != start:
        rows.append(x)
        x = step(x)
    return rows


def covers(rows):
    """Yield the cover data for all phases of a supplied ordinary lap."""
    top = max(x[-1] for x in rows)
    period = len(rows)
    soon = [None]*(len(rows[0])-1)
    tape = rows*2
    for t in range(2*period-1, -1, -1):
        x = tape[t]
        mask = contacts(x)
        for i in range(len(soon)):
            if mask & (2 << i):
                soon[i] = t
        if t < period:
            if None in soon:
                return
            first = tuple(v-t for v in soon)
            end = max(t+1, max(soon, default=t))
            yield x, Cover(first, max(y[-1] for y in tape[t:end]), top)


def tables(width):
    """Enumerate all stopped-basin rows in ascending widths through width."""
    if width < 1:
        raise ValueError("positive width required")
    table = {(0,): Cover((), 0, 0)}
    yield table
    for _ in range(1, width):
        larger = {}
        for x, info in table.items():
            for q in range(x[-1], info.top+2):
                y = x+(q,)
                if y not in larger:
                    larger.update(covers(orbit(y)))
                    assert y in larger
        table = larger
        yield table


def launches(x, info):
    """Yield admissible new head q and wait for its first meeting."""
    t = 0
    for q in range(info.before+2, info.top+2):
        while x[-1] < q-1:
            t += 1
            x = step(x)
        yield q, t


def join(x, q, suffix):
    return x+tuple(q+v for v in suffix)


def split(x, info):
    """Invert a nontrivial launch into the prefix and normalized suffix."""
    c = info.cut
    if not c:
        raise ValueError("trivial cover")
    q = x[c]
    return x[:c], q, tuple(v-q for v in x[c:])


def nodes(x, info):
    """Yield (cut, slack, wait) for every nontrivial recursive split."""
    stack = []
    for i, t in enumerate(info.first, 1):
        if not t:
            continue
        while stack and info.first[stack[-1]-1] <= t:
            stack.pop()
        j = stack[-1] if stack else 0
        yield i, (i-j)-(x[i]-x[j]), t
        stack.append(i)


def slack(x, info):
    """Maximum launch slack in the complete recursive decomposition."""
    return max((d for _, d, _ in nodes(x, info)), default=0)


def exceptions(x, info, cap, horizon):
    """Count nodes exceeding both the slack cap and the wait horizon."""
    return sum(d > cap and t > horizon for _, d, t in nodes(x, info))


def census(table):
    """Count candidate launches by slack, and rows by nested slack."""
    launch = Counter()
    nested = Counter()
    for x, info in table.items():
        n = len(x)
        launch.update(range(n-1-info.top, n-1-info.before))
        nested[slack(x, info)] += 1
    return launch, nested

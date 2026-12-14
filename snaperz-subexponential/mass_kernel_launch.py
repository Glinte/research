"""First contact times and the last joining cut on stopped-basin rows."""

from collections import Counter
from fractions import Fraction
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


def reciprocal(atlas, horizon):
    """Coefficients of t/P_h(t,z), through the widths supplied in atlas.

    The index is the power of t and a Counter maps powers of z to signed
    coefficients. Only h+2 consecutive tables, starting at width one, are
    needed. Additional tables check the vanishing tail.
    """
    counts = [Counter(len(x)-1-x[-1] for x, info in table.items()
                      if info.end <= horizon) for table in atlas]
    denominator = [Counter({0: 1})]
    for j in range(1, len(counts)):
        coeff = Counter()
        for i in range(1, j+1):
            for a, u in counts[i].items():
                for b, v in denominator[j-i].items():
                    coeff[a+b] -= u*v
        denominator.append(Counter({a: u for a, u in coeff.items() if u}))
    return denominator


def free_probability(denominator, b=Fraction(1, 2)):
    """Stationary probability that a cut stays free through the horizon."""
    t = b*(1-b)
    return sum(t**j*sum(c/b**k for k, c in term.items())
               for j, term in enumerate(denominator))


def records(info):
    """Weak record highs among strictly positive first contact times."""
    high = 1
    for i, t in enumerate(info.first, 1):
        if t >= high:
            yield i, t
            high = t


def horizon_rows(table, h):
    """Yield the finite trajectories and degrees supporting pi_h."""
    for x, info in table.items():
        if info.end <= h:
            path = [x]
            for _ in range(h):
                path.append(step(path[-1]))
            yield path, len(x)-1-max(y[-1] for y in path)


def stopping_words(table, h):
    """Positive-mass stopping words of the inverse occupancy process."""
    for path, degree in horizon_rows(table, h):
        x = path[-1]
        word = [0]*(len(x)+1-degree)
        for i in x:
            word[i] += 1
        yield tuple(word), path[0]


def paired_word(letters, stagger=False):
    """Decode a finite occupancy prefix in the stationary paired law."""
    i = int(stagger)
    word = [2*letters[0]] if i and letters else []
    while i < len(letters):
        odd = int(letters[i] > 0)
        word.append(2*letters[i]-odd)
        if i+1 < len(letters):
            word.append(2*letters[i+1]+odd)
        i += 2
    return tuple(word)


def paired_turn(c, d, e):
    """Compressed letters after the inverse sweep across a pair boundary."""
    if c == d == 0:
        return 0, e
    if e:
        return d+1, e-1
    if c:
        return 0, d
    return 1, d-1


def wait_path(x, atlas):
    """Read the unique sequence of appends generating x in the launch walk.

    atlas is the list of tables through len(x). For each draw yield the
    appended block, horizon, horizon degree, and following geometric draw.
    A final None stands for all draws that terminate the walk.
    """
    path = [(0, 0), *records(atlas[len(x)-1][x]), (len(x), None)]
    for (i, start), (j, wait) in zip(path, path[1:]):
        v = tuple(a-x[i] for a in x[i:j])
        h = max(0, start-1)
        row = v
        top = row[-1]
        for _ in range(h):
            row = step(row)
            top = max(top, row[-1])
        degree = len(v)-1-top
        prefix = atlas[j-1][x[:j]]
        draw = None if wait is None else x[j]-prefix.before-1
        yield v, h, degree, draw

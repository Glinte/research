"""Erodible period-26 trajectories encoded by a straight-line program."""

from dataclasses import dataclass

from snaperz import sweep

HEAD = "2020220021102101"
# Added ranks, weight, new erasure residue. See period26-code.md.
BLOCKS = {
    "a": ("121011204000301031003001", 77, 17),
    "b": ("1210112012014000411000201130012020210201400101", 166, 12),
    "0": ("12101120400014000411000201130012020210201400101", 166, 17),
    "1": ("12101120400050000311100120400030013010120310101", 167, 17),
    "c": ("1210112040003010310011210122010211050010030021102101", 208, 17),
}


def positions(x):
    return tuple(i for i, count in enumerate(x) for _ in range(count))


def table(suffix):
    """The 26 rows of relative particle positions, possibly negative."""
    word = tuple(map(int, HEAD + suffix))
    n = len(HEAD) if suffix else 0
    x, rows = word, []
    for _ in range(26):
        rows.append(tuple(i-n for i in positions(x)[n:]))
        x = sweep(x)
    if x != word:
        raise ValueError("invalid code word")
    return tuple(rows)


TABLES = {"": table(""), **{a: table(r) for a, (r, _, _) in BLOCKS.items()}}
HEIGHT = max(j-x for rows in TABLES.values() for row in rows
             for j, x in enumerate(row, 1))


@dataclass(frozen=True)
class Summary:
    width: int
    weight: int
    residue: int


class Program:
    """Each instruction is a single letter or a pair of earlier indices.

    The last instruction produces the message. An empty program produces
    just the head. All times are relative to phase zero of the head.
    """

    def __init__(self, instructions=()):
        ops = self.ops = tuple(instructions)
        data = self.data = []
        for i, op in enumerate(ops):
            if isinstance(op, str) and op in BLOCKS:
                word, w, r = BLOCKS[op]
                data.append(Summary(len(word), w, r))
            elif (isinstance(op, tuple) and len(op) == 2
                  and all(type(j) is int and 0 <= j < i for j in op)):
                a, b = (data[j] for j in op)
                data.append(Summary(a.width + b.width, a.weight + b.weight, a.residue))
            else:
                raise ValueError("invalid instruction")
        self.width = len(HEAD) + (data[-1].width if data else 0)
        self.weight = data[-1].weight if data else 0

    @classmethod
    def literal(cls, message):
        ops = []
        for letter in message:
            ops.append(letter)
            if len(ops) > 1:
                ops.append((len(ops)-2, len(ops)-1))
        return cls(ops)

    def state(self, t=0):
        """Expand the whole requested phase."""
        x = [0]*self.width
        for site in TABLES[""][t % 26]:
            x[site] += 1
        stack = [len(self.ops)-1] if self.ops else []
        offset = len(HEAD)
        while stack:
            i = stack.pop()
            op = self.ops[i]
            if isinstance(op, str):
                for site in TABLES[op][t % 26]:
                    x[offset+site] += 1
                offset += self.data[i].width
                t += self.data[i].weight
            else:
                stack.extend(reversed(op))
        return tuple(x)

    def position(self, rank, t=0):
        """Zero-based position of a one-based particle rank."""
        if not 1 <= rank <= self.width:
            raise IndexError(rank)
        if rank <= len(HEAD):
            return TABLES[""][t % 26][rank-1]
        i, offset = len(self.ops)-1, len(HEAD)
        while not isinstance(self.ops[i], str):
            a, b = self.ops[i]
            left = self.data[a]
            if rank <= offset + left.width:
                i = a
            else:
                i = b
                offset += left.width
                t += left.weight
        return offset + TABLES[self.ops[i]][t % 26][rank-offset-1]

    def entry(self, site, t=0):
        if not 0 <= site < self.width:
            raise IndexError(site)
        return sum(self.position(i, t) == site
                   for i in range(site+1, min(site+HEIGHT, self.width)+1))

    def terminal(self, t, steps):
        """Number of terminal ones among t,...,t+steps-1."""
        if steps < 0:
            raise ValueError("negative interval")
        q, r = divmod(steps, 26)
        return steps - q - ((22-t-self.weight) % 26 < r)

    def lifetime(self, t=0):
        return 52 + self.weight - ((t+self.weight-21) % 26)

    def remaining(self, t, steps):
        """Width after erasure for steps ticks. Read that prefix at t+steps."""
        if steps < 0:
            raise ValueError("negative interval")
        if steps >= self.lifetime(t):
            return 0
        remaining = self.width
        e = (t+self.weight-21) % 26
        stack = [len(self.ops)-1] if self.ops else []
        while stack:
            i = stack.pop()
            summary = self.data[i]
            duration = summary.weight + summary.residue - e
            if steps >= duration:
                steps -= duration
                e = summary.residue
                remaining -= summary.width
            elif isinstance(self.ops[i], str):
                op = self.ops[i]
                phase = (e+21-summary.weight) % 26
                break
            else:
                stack.extend(self.ops[i])
        else:
            op = ""
            phase = (e+21) % 26

        rows = TABLES[op]
        for j in range(len(rows[0])-1, -1, -1):
            # Height one at rank j+1 is contact, at a strictly later tick.
            wait = next(d for d in range(1, 27) if rows[(phase+d) % 26][j] == j)
            if steps < wait:
                return remaining
            phase += wait
            steps -= wait
            remaining -= 1
        raise AssertionError("partial block should contain a surviving rank")

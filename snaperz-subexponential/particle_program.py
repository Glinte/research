"""Random access to periodic particle histories encoded by shifted blocks."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Summary:
    width: int
    weight: int
    residue: int


class ParticleProgram:
    """Each instruction is a single letter or a pair of earlier indices.

    The last instruction produces the message. An empty program omits
    the middle blocks. All times are relative to phase zero of the head.
    """

    # Subclasses supply a common cycle, a head and a table per symbol.
    # An optional ending uses the phase just after the message.
    ending = None

    def __init__(self, instructions=()):
        ops = self.ops = tuple(instructions)
        data = self.data = []
        for i, op in enumerate(ops):
            if isinstance(op, str) and op in self.blocks:
                word, w, r = self.blocks[op]
                data.append(Summary(len(word), w, r))
            elif (isinstance(op, tuple) and len(op) == 2
                  and all(type(j) is int and 0 <= j < i for j in op)):
                a, b = (data[j] for j in op)
                data.append(Summary(a.width + b.width, a.weight + b.weight, a.residue))
            else:
                raise ValueError("invalid instruction")
        self.head_width = len(self.tables[""][0])
        self.message_end = self.head_width + (data[-1].width if data else 0)
        self.width = self.message_end + (len(self.ending[0]) if self.ending else 0)
        self.weight = data[-1].weight if data else 0

    @classmethod
    def literal(cls, message, **kwargs):
        ops = []
        for letter in message:
            ops.append(letter)
            if len(ops) > 1:
                ops.append((len(ops)-2, len(ops)-1))
        return cls(ops, **kwargs)

    def state(self, t=0):
        """Expand the whole requested phase."""
        x = [0]*self.width
        for site in self.tables[""][t % self.period]:
            x[site] += 1
        stack = [len(self.ops)-1] if self.ops else []
        offset = self.head_width
        while stack:
            i = stack.pop()
            op = self.ops[i]
            if isinstance(op, str):
                for site in self.tables[op][t % self.period]:
                    x[offset+site] += 1
                offset += self.data[i].width
                t += self.data[i].weight
            else:
                stack.extend(reversed(op))
        if self.ending:
            for site in self.ending[t % self.period]:
                x[offset+site] += 1
        return tuple(x)

    def position(self, rank, t=0):
        """Zero-based position of a one-based particle rank."""
        if not 1 <= rank <= self.width:
            raise IndexError(rank)
        if rank <= self.head_width:
            return self.tables[""][t % self.period][rank-1]
        if rank > self.message_end:
            row = self.ending[(t+self.weight) % self.period]
            return self.message_end + row[rank-self.message_end-1]
        i, offset = len(self.ops)-1, self.head_width
        while not isinstance(self.ops[i], str):
            a, b = self.ops[i]
            left = self.data[a]
            if rank <= offset + left.width:
                i = a
            else:
                i = b
                offset += left.width
                t += left.weight
        return offset + self.tables[self.ops[i]][t % self.period][rank-offset-1]

    def entry(self, site, t=0):
        if not 0 <= site < self.width:
            raise IndexError(site)
        return sum(self.position(i, t) == site
                   for i in range(site+1, min(site+self.height, self.width)+1))

    def _remove(self, rows, t, steps):
        """Remove ranks of this table until time runs out or the table ends."""
        for j in range(len(rows[0])-1, -1, -1):
            wait = next(d for d in range(1, self.period+1)
                        if rows[(t+d) % self.period][j] == j)
            if steps < wait:
                return j+1, steps
            t += wait
            steps -= wait
        return 0, steps

    def remaining(self, t, steps):
        """Width after erasure for steps ticks. Read that prefix at t+steps."""
        if steps < 0:
            raise ValueError("negative interval")
        if steps >= self.lifetime(t):
            return 0
        remaining = self.message_end
        if self.ending:
            left, unused = self._remove(self.ending, t+self.weight, steps)
            if left:
                return remaining+left
            t += steps-unused
            steps = unused
        e = (t+self.weight-self.origin) % self.period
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
                phase = (e+self.origin-summary.weight) % self.period
                break
            else:
                stack.extend(self.ops[i])
        else:
            op = ""
            phase = (e+self.origin) % self.period

        rows = self.tables[op]
        left, _ = self._remove(rows, phase, steps)
        if not left:
            raise AssertionError("partial block should contain a surviving rank")
        return remaining - len(rows[0]) + left

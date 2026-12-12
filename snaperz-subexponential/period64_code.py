"""Erodible messages of ordinary period 64 in the alternating even sectors."""

from particle_program import ParticleProgram
from snaperz import sweep

# Each character is one occupancy, with D representing thirteen.
HEAD = "1111111131001113020013020013001D00020000000000"
BLOCKS = {
    "0": ("D1110000020004020000000011111111511111110000", 150, 13),
    "1": ("11310011310011130031001111130200310017000000", 182, 51),
    "a": ("11310011310071113111310000000000", 144, 51),
}
EXITS = {2: 10, 4: 16}


def table(symbol="", exit_width=2):
    """Use a short ordinary sweep to get one segment's relative positions."""
    word = HEAD + BLOCKS.get(symbol, ("",))[0] + "1"*exit_width
    x = start = tuple(int(c, 16) for c in word)
    rows = []
    for _ in range(64):
        positions = tuple(i for i, count in enumerate(x) for _ in range(count))
        if symbol:
            row = positions[len(HEAD):-exit_width]
        else:
            row = positions[-exit_width:]
        rows.append((positions[:len(HEAD)], tuple(i-len(HEAD) for i in row)))
        x = sweep(x)
    if x != start:
        raise ValueError("invalid short word")
    return tuple(zip(*rows, strict=True))


TABLES = {"": table()[0], **{a: table(a)[1] for a in BLOCKS}}
ENDINGS = {m: table(exit_width=m)[1] for m in EXITS}


class Program(ParticleProgram):
    blocks = BLOCKS
    tables = TABLES
    height = 16
    period = 64
    origin = 48

    def __init__(self, instructions=(), exit_width=2):
        """Use letters 0, 1, a and concatenations of two earlier indices."""
        if exit_width not in ENDINGS:
            raise ValueError("exit width two or four required")
        self.ending = ENDINGS[exit_width]
        self.extra = EXITS[exit_width]
        super().__init__(instructions)

    def terminal(self, t, steps):
        """Terminal-one count over ordinary states at t through t+steps-1."""
        if steps < 0:
            raise ValueError("negative interval")
        q, r = divmod(steps, self.period)
        last = len(self.ending[0])-1
        return sum(q + ((i-t-self.weight) % self.period < r)
                   for i, row in enumerate(self.ending) if row[-1] == last)

    def lifetime(self, t=0):
        """Time to empty under sweep followed by terminal-one deletion."""
        w = self.weight + self.extra
        return 231 + w - ((t+w-self.origin) % self.period)

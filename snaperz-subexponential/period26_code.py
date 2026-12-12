"""Erodible period-26 trajectories encoded by a straight-line program."""

from particle_program import ParticleProgram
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


class Program(ParticleProgram):
    blocks = BLOCKS
    tables = TABLES
    height = HEIGHT
    period = 26
    origin = 21

    def terminal(self, t, steps):
        """Number of terminal ones among t,...,t+steps-1."""
        if steps < 0:
            raise ValueError("negative interval")
        q, r = divmod(steps, 26)
        return steps - q - ((22-t-self.weight) % 26 < r)

    def lifetime(self, t=0):
        return 52 + self.weight - ((t+self.weight-21) % 26)

"""Verify short projected-wall paths and count guaranteed positive extensions."""

from pathlib import Path
from typing import NamedTuple

from wall_ports import Ports


class Bound(NamedTuple):
    height: int
    cut: int
    surplus: int
    largest_step_surplus: int

    def labels(self, hidden):
        """Lower bound on labels present at the largest allowed mass."""
        if type(hidden) is not int or hidden < 2:
            raise ValueError("the projection needs at least two hidden cells")
        if hidden < self.surplus:
            return 1
        return ballot(hidden+2, self.height-self.cut)


def ballot(up, down):
    """Nonnegative walks with up steps +1 and down steps -2."""
    if min(up, down) < 0:
        raise ValueError("negative step count")
    row = [1] * (up+1)
    for j in range(1, down+1):
        next_row = [0] * (up+1)
        for i in range(2*j, up+1):
            next_row[i] = next_row[i-1]+row[i]
        row = next_row
    return row[up]


def verify(height, word, cut=16, table=None):
    """Q reflects, D strips a positive digit, r in 0..9 takes W at B+r."""
    if type(height) is not int or type(cut) is not int or not height >= cut >= 1:
        raise ValueError("need height >= cut >= 1")
    if table is None:
        table = Ports()
    x = (0,)*(height-1)
    required = peak = 0
    for letter in word:
        h = len(x)+1
        b, g = table.birth(x)
        mass = b
        if letter == "Q":
            x = table.turn(x)
        elif letter == "D":
            if h == cut or x[-1] == 0:
                raise ValueError("can only strip a positive digit above the cut")
            x = x[:-1]
        elif letter in "0123456789":
            mass += int(letter)
            x, _ = table.outside(mass, x)
            if h < height and (mass-b+g < 1 or table.zeros(mass, x) < 1):
                raise ValueError("a lower reflection has a zero-length endpoint")
        else:
            raise ValueError("unknown step")
        peak = max(peak, mass-h-1)
        required = max(required, mass-h-1+2*(height-h))
    if len(x)+1 != cut or table.birth(x)[1] < 1:
        raise ValueError("need a final address of positive initial duration at the cut")
    surplus = table.birth(x)[0]-cut-1
    if surplus:
        raise ValueError("the final address must have minimum mass")
    return Bound(height, cut, max(required, 2*(height-cut)), peak)


def certificates():
    table = Ports()
    source = Path(__file__).with_name("results")/"prefix-descent.txt"
    for line in source.read_text().splitlines():
        h, word = line.split()
        yield verify(int(h), word, table=table)


if __name__ == "__main__":
    for bound in certificates():
        d = max(2, bound.surplus)
        print(bound.height, d, bound.largest_step_surplus, bound.labels(d))

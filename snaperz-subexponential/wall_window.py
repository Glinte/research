"""Count physical transfers from the all-ones phase using a repeated block of cuts."""

import argparse
import json
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

from erasure_bulk import bulks


class Window(NamedTuple):
    """Equal deletion records at start and start+period. See wall-window.md."""

    start: int
    period: int
    base: int

    def fold(self, n):
        """Keep at least one copy of the inserted block when there is a repeat."""
        extra = max(0, (n-self.base)//self.period-1)
        return n-extra*self.period, extra


SHORT = Window(32, 32, 64)
LONG = Window(5376, 64, 6656)


def discover(steps, width=None):
    """Construct a window from the all-ones eroder, charging the whole horizon."""
    for row in bulks(steps):
        if width is not None and row.start+2*row.period > width:
            return Window(width, 1, width)  # Later periods and starts cannot shrink.
    k, d = row.start, row.period
    lost = k-len(row.cap)
    return Window(k, d, k+((lost+d-1)//d)*d)


def window(n, steps):
    """Use proved windows when available, otherwise compute one as needed."""
    if steps <= 475:
        return SHORT
    if steps <= 246317:
        return LONG
    if n <= LONG.base+LONG.period:
        return Window(n, 1, n)
    return discover(steps, n)


class Column(NamedTuple):
    end: int       # final occupancy at site h
    pulls: int     # active pulls from h to h-1
    mass: int      # total mass pulled
    pushes: int    # unit pushes from h-1 to h


@dataclass(frozen=True)
class Profile:
    steps: int
    visits: int    # positive terminal times in 1,...,steps
    rule: Window
    extra: int
    columns: tuple[Column, ...]

    @property
    def width(self):
        return len(self.columns)+self.extra*self.rule.period

    def column(self, h):
        """Lookup at a zero-based site. Column zero has no incoming gate."""
        if type(h) is not int or not 0 <= h < self.width:
            raise ValueError("site outside the row")
        k, d, _ = self.rule
        if h >= k:
            h -= min(self.extra, (h-k)//d)*d
        return self.columns[h]

    def totals(self):
        """Total final mass, active pulls, transferred mass and unit pushes."""
        k, d, _ = self.rule
        block = self.columns[k:k+d]
        return Column(*(sum(x[i] for x in self.columns)+self.extra*sum(x[i] for x in block)
                        for i in range(len(Column._fields))))


def count(engine, n, steps, *, derive=False):
    """Simulate the representative width and leave its repeated section compressed."""
    if type(n) is not int or n < 1:
        raise ValueError("width must be positive")
    if type(steps) is not int or not 0 <= steps < 2**32:
        raise ValueError("steps must fit in an unsigned 32-bit integer")
    rule = discover(steps, n) if derive else window(n, steps)
    width, extra = rule.fold(n)
    if width >= 2**32:
        raise ValueError("representative width does not fit in an unsigned 32-bit integer")
    result = subprocess.check_output([engine, str(width), str(steps)], text=True)
    visits, *lines = result.splitlines()
    cols = tuple(Column(*map(int, line.split())) for line in lines)
    left = 0
    for h, col in enumerate(cols):
        if left-h != col.mass-col.pushes:
            raise ArithmeticError(f"unbalanced transfer counts at cut {h}")
        left += col.end
    if len(cols) != width or left != width:
        raise ArithmeticError("incorrect representative width or mass")
    return Profile(steps, int(visits), rule, extra, cols)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("engine", type=Path)
    parser.add_argument("width", type=int)
    parser.add_argument("steps", type=int)
    parser.add_argument("--site", type=int, help="also report one zero-based column")
    parser.add_argument("--derive", action="store_true", help="derive the window from scratch")
    args = parser.parse_args()
    p = count(args.engine.resolve(), args.width, args.steps, derive=args.derive)
    total = p.totals()
    output = {"width": p.width, "simulated": len(p.columns), "steps": p.steps,
              "visits": p.visits, "pulls": total.pulls, "mass": total.mass,
              "pushes": total.pushes}
    if args.site is not None:
        output["site"] = args.site
        output["column"] = p.column(args.site)._asdict()
    print(json.dumps(output))


if __name__ == "__main__":
    main()

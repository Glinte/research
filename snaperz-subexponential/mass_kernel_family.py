"""Unimodal first returns from a weighted reservoir to another reservoir."""

from dataclasses import dataclass

from arithmetic_return_family import Family
from section_prefix_recognizer import section_prefix_clock
from snaperz import sweep


@dataclass
class Run:
    """Physical row with empty storage initially, after a whole release."""

    family: Family
    row: tuple
    free: int
    wait: int = 0
    load: int = 0
    ticks: int = 0

    def at_pull(self):
        return not (self.free or self.load or self.wait)

    def tick(self):
        if self.at_pull():
            self.load = self.row[0]
            self.row = (0,)+self.row[1:]
            self.wait = self.family.d
        if self.wait:
            self.wait -= 1
        elif self.load:
            self.row = (self.row[0]+1,)+self.row[1:]
            self.load -= 1
            if not self.load:
                self.free = self.family.q
        else:
            self.free -= 1
        self.row = sweep(self.row)
        self.ticks += 1

    def clear(self):
        """Stop at the first contact, accelerating long autonomous waits."""
        while self.row[-1]:
            self.tick()
            if not self.wait or not self.row[-1]:
                continue
            start = self.row
            t = self.ticks
            while self.wait and self.row[-1]:
                self.tick()
                if self.row == start:
                    period = self.ticks-t
                    skip = (self.wait//period)*period
                    self.wait -= skip
                    self.ticks += skip
                    break


def probe(family, k):
    """Return contact time if it opens k strict falls ending at a pull."""
    run = Run(family, (1,)*(k+1), family.q)
    run.clear()
    contact = run.ticks
    for r in range(k-1, 0, -1):
        run.tick()
        if run.row[r]:
            return None
    if run.at_pull() and run.row == (k+1,)+(0,)*k:
        return contact
    return None


def reduce(family, k):
    """Weighted first return after removing k sites by the strict fall rule."""
    if not isinstance(family, Family) or type(k) is not int or k < 1:
        raise ValueError("expected a weighted family and a positive removal")
    if k >= 1307:
        return None
    if family.q >= 435:
        if k == 16 and family.q == 451:
            return Family(family.d+32, 435)
        return None
    contact = probe(family, k)
    if contact is not None:
        return Family(family.d+2*k, contact-1)
    return None


def orbit(x):
    """Isolated ordinary orbit on a fixed number of sites."""
    y = x
    while True:
        yield y
        y = sweep(y)
        if y == x:
            return


def packed_candidates():
    """Filter q <= 435 by necessary conditions on the first packed step."""
    phases = [(1,)*16]
    for _ in range(435):
        phases.append(sweep(phases[-1]))
        if phases[-1][-1]:
            raise AssertionError("an early transfer would couple the blocks")
    target = phases[-1]
    if target[:2] != (2, 0):
        raise AssertionError("wrong target head")
    six = set(orbit(target[2:8]))
    if len(six) != 6 or any(x[-1] for x in six):
        raise AssertionError("expected a silent width-six orbit")
    if not sweep(target[8:])[-1]:
        raise AssertionError("expected a nonsilent width-eight orbit")

    by_head = [i for i, x in enumerate(phases) if x[:2] == (2, 0) and x[2]]
    by_six = [i for i in by_head if phases[i][2:8] in six]
    by_eight = [i for i in by_six if any(x[-1] for x in orbit(phases[i][8:]))]

    def suspension(x):
        return section_prefix_clock(x[8:]+x[:9])["status"]

    final = [i for i in by_eight if suspension(phases[i]) == suspension(target)]
    return by_head, by_six, by_eight, final


if __name__ == "__main__":
    for survivors in packed_candidates():
        print(len(survivors), survivors)

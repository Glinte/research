"""Erodible cap-six realization of a triangular base-four permutation."""

from dataclasses import dataclass
from functools import cache

from arithmetic_return_family import inverse_sweep

SLOT = 56
SHIFT = 34
PACKET = "2.....--0.2.....--0" + "."*37
IDLE = "."*SLOT
SEED = "150000111300"
ROWS = (
    "04020002310000",
    "02020013310000",
    "02310002310000",
    "00111151020000",
)
HIDDEN = (ROWS[1], "02110013310000", "04000013310000")
MARKS = (2, 4, 6, 12, 14, 16)


def advance(z):
    """Update left to right with the NEW predecessor, one slot in inverse time."""
    carry = 1
    out = []
    for a in z:
        a = (a+carry) % 4
        out.append(a)
        carry = int(a == 3)
    return tuple(out)


def retreat(z):
    """One slot in ordinary forward time, using the OLD predecessor."""
    return tuple((a-(i == 0 or z[i-1] == 3)) % 4 for i, a in enumerate(z))


def ages(z):
    """Trailing idle lengths modulo three before the present input slot."""
    age = 0
    out = []
    for a in z:
        out.append(age)
        age = 0 if a == 3 else (age+a+1) % 3
    return tuple(out)


def _row(a, age):
    return HIDDEN[age] if a == 1 else ROWS[a]


def _gate(y, symbol):
    # The tag '0' means that zero is required at the input, unlike '.'.
    if symbol != "." and (symbol == "-") != bool(y[0]):
        raise AssertionError("incompatible incoming flux")
    if y[-1] > 1:
        raise AssertionError("the temporary right end would emit mass")
    z = inverse_sweep(y)
    change = -1 if symbol == "-" else 0 if symbol == "." else int(symbol)
    return (z[0]+change,)+z[1:]


def _signal(x):
    a, b = x[-3:-1]
    return "." if not a else "-" if b else str(a-1)


@cache
def _block(row, active):
    y = tuple(map(int, row))
    states = []
    for c in PACKET if active else IDLE:
        states.append(y)
        y = _gate(y, c)
    return tuple(states), y


def _check(z):
    if any(type(a) is not int or not 0 <= a < 4 for a in z):
        raise ValueError("base-four digits required")


def state(z, phase=0):
    """Construct the physical word at an inverse-time phase in [0,56)."""
    z = tuple(z)
    _check(z)
    if type(phase) is not int or not 0 <= phase < SLOT:
        raise ValueError("inverse-time phase outside the slot")
    row = _block(SEED, False)[0][phase]
    out = list(row[:-2])
    slot = 0
    age, future = ages(z), advance(z)
    for i in range(len(z)):
        target, offset = divmod(phase-SHIFT*i, SLOT)
        while slot > target:
            z = retreat(z)
            slot -= 1
            age, future = ages(z), advance(z)
        active = i == 0 or future[i-1] == 3
        row = _block(_row(z[i], age[i]), active)[0][offset]
        out.extend(row[:-2])
    out.extend(row[-2:])
    return tuple(out)


@dataclass(frozen=True)
class Lap:
    slots: int
    pulses: int

    @property
    def period(self):
        return SLOT*self.slots

    @property
    def visits(self):
        return len(MARKS)*self.pulses


def lap(z):
    """Count by the base-four orbit. This may still take exponential time."""
    z = tuple(z)
    _check(z)
    y = z
    ticks = pulses = 0
    while True:
        ticks += 1
        y = advance(y)
        pulses += int(not y or y[-1] == 3)
        if y == z:
            return Lap(ticks, pulses)


def certificate():
    """Check all eleven finite blocks and local age transitions."""
    seen = set()
    for a in (None, 0, 1, 2, 3):
        for age in range(3):
            for active in (False, True):
                if a is None:
                    if active or age:
                        continue
                    src = dest = SEED
                    shift = 0
                    emit = True
                else:
                    if active and age:
                        continue
                    b = (a+active) % 4
                    src = _row(a, age)
                    dest = _row(b, 0 if active else (age+1) % 3)
                    emit = b == 3
                    shift = SHIFT
                    before = 0 if a == 3 else (age+a+1) % 3
                    after = 0 if b == 3 else ((0 if active else age+1)+b+1) % 3
                    if (emit and before) or after != (0 if emit else (before+1) % 3):
                        raise AssertionError("wrong age")
                states, end = _block(src, active)
                seen.add((src, active))
                if end != tuple(map(int, dest)):
                    raise AssertionError("wrong endpoint")
                output = PACKET if emit else IDLE
                if "".join(map(_signal, states)) != output[-shift:]+output[:-shift]:
                    raise AssertionError("wrong output")
                if tuple(i for i, y in enumerate(states) if y[-1]) != (
                        tuple(i+shift for i in MARKS) if emit else ()):
                    raise AssertionError("wrong terminal marks")
                if a is None and len({y[:-2] for y in states}) != SLOT:
                    raise AssertionError("seed phases collide")
                touched = set()
                for t, y in enumerate(states):
                    if min(y) < 0 or max(y) > 6:
                        raise AssertionError("occupancy out of bounds")
                    if t % 2 == 0:
                        for l, r in zip(y[::2], y[1::2]):
                            if not (l == 0 and r % 2 == 0 or l % 2 == r % 2 == 1):
                                raise AssertionError("wrong sector")
                    h = len(y)-sum(y)
                    if h not in range(3):
                        raise AssertionError("wrong incoming height")
                    for i, value in enumerate(y, 1):
                        h += value-1
                        if not 0 <= h <= 5:
                            raise AssertionError("prefix surplus out of bounds")
                        if not h:
                            touched.add(i)
                if (a is None or a == 2 and active) and len(touched) != len(end):
                    raise AssertionError("missing contact")
    return len(seen)

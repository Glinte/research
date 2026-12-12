"""Stop either of two moving codes at a positive right tail, one bit at a time."""

from dataclasses import dataclass
from itertools import product

import critical_shift
import native_window
from arithmetic_return_family import inverse_sweep


@dataclass(frozen=True)
class Code:
    rows: tuple
    steps: int
    deposited: tuple
    increment: tuple

    @property
    def pitch(self):
        return len(self.deposited[0])

    @property
    def width(self):
        return sum(len(row[0]) for row in self.rows)

    def atom(self, position):
        """Return (bit index from the right, cell for 0, cell for 1)."""
        group, offset = divmod(position, self.width)
        for j, (u, v) in enumerate(self.rows):
            if offset < len(u):
                return -(group * len(self.rows) + j), u[offset], v[offset]
            offset -= len(u)
        raise AssertionError("invalid code")

    def encode(self, bits):
        """Whole groups in left to right order."""
        if len(bits) % len(self.rows):
            raise ValueError("use whole groups")
        return tuple(
            v for j, b in enumerate(bits) for v in self.rows[j % len(self.rows)][b]
        )

    def tail(self, bits, head=1):
        """Frozen part followed by the new head, given removed bits left to right."""
        out = []
        gain = 0
        for bit in bits:
            a, *rest = self.deposited[bit]
            out.extend((a + gain, *rest))
            gain = self.increment[bit]
        return tuple(out) + (head + gain,)


CRITICAL = Code(critical_shift.WORDS, 8, ((4, 1, 2), (5, 1, 2)), (4, 3))
NATIVE = Code(native_window.WORDS, 10, ((8, 1, 1, 1), (6, 1, 1, 1)), (3, 5))


def evolve(x, t):
    for _ in range(t):
        x = inverse_sweep(x)
    return x


def certificate(code, *, translate=False):
    """Check all independent assignments in one period and at the right boundary.

    With translate=True verify whole-line translation instead. The extra outer
    sites in the finite calculation are discarded by radius-one locality.
    """
    d = code.pitch
    t = code.steps + d if translate else code.steps

    def before(i):
        return code.atom(i) if translate or i < 0 else (0, 1, 1)

    def after(i):
        if translate:
            return code.atom(i - d)
        if i < -d:
            b, u, v = code.atom(i + d)
            return b + 1, u, v
        return 1, code.tail((0,))[i + d], code.tail((1,))[i + d]

    sites = range(code.width) if translate else range(-t - code.width, 1)
    count = largest = 0
    for i in sites:
        cone = [before(j) for j in range(i - t, i + t + 1)]
        target = after(i)
        keys = sorted({b for b, u, v in cone + [target] if u != v})
        largest = max(largest, len(keys))
        for values in product((0, 1), repeat=len(keys)):
            data = dict(zip(keys, values, strict=True))

            def value(b, u, v, data=data):
                return v if data.get(b, 0) else u

            got = evolve(tuple(value(*a) for a in cone), t)[t]
            if got != value(*target):
                raise AssertionError((i, data, got, value(*target)))
            count += 1
    return count, largest


if __name__ == "__main__":
    for name, code in (("critical", CRITICAL), ("native", NATIVE)):
        print(name, certificate(code), certificate(code, translate=True))

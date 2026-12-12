"""Shorter ordinary realizations of the circular ternary counter."""

from dataclasses import dataclass
from functools import cache

from frontier_counter import BITS, MARK, action, pad, require
from frontier_retention import untriangle
from frontier_rotation import Count
from frontier_six_register import LINEAR, NONLINEAR, REGISTER, execute


@dataclass(frozen=True)
class Template:
    cap: int
    spacing: int
    shapes: tuple
    first: tuple
    between: tuple
    second: tuple
    end: tuple

    @property
    def price(self):
        return 4+3*self.spacing

    def shape(self, symbol):
        a, b = BITS[symbol]
        return self.shapes[a+2*b]

    def word(self, symbol):
        """Alternating zero-run lengths and positive letters, starting with no zeros."""
        a, b = BITS[symbol]
        return ((0, 1+a) + self.first + (2-a,) + self.between
                + (1+b,) + self.second + (2-b,) + self.end)

    @property
    def length(self):
        w = self.word(0)
        return sum(w[::2])+len(w)//2

    @property
    def mass(self):
        return sum(self.word(0)[1::2])

    @cache
    def verify(self):
        """Check all sixteen ordinary transitions and their local orbit bounds."""
        delays = self.word(0)[::2]
        require(delays[0] == 0 and min(delays[1:]) > 0)
        require(delays.count(max(delays)) == 1)
        require(len(set(self.shapes)) == len({self.word(i) for i in range(4)}) == 4)
        for c in range(4):
            require(sum(self.shape(c)) == sum(self.shape(0)))
            require(self.word(c)[::2] == delays)
            require(sum(self.word(c)[1::2]) == self.mass)
            for x in range(4):
                z, w, top = execute(self.price, self.shape(c), self.word(x))
                require(z == self.shape(action(c, x)))
                require(w == self.word(c) and top <= self.cap)
        return True

    def width(self, trits):
        if type(trits) is not int or trits < 1:
            raise ValueError("positive number of trits required")
        return ((self.spacing+2)*(self.length*trits-1) + self.mass*trits
                + sum(self.shape(MARK))+2)

    def count(self, trits):
        self.width(trits)
        self.verify()
        macros = (trits+1)*3**trits
        return Count((self.price*self.length+self.mass)*macros, 0,
                     (self.spacing+1)*self.length*macros, "short ternary counter")

    def code_parts(self, trits):
        """Yield repeated units for the all-zero initial counter."""
        self.width(trits)
        self.verify()
        w = self.word(0)
        for i in range(trits):
            for j in range(1, len(w), 2):
                yield (2+w[j],)+(1,)*self.spacing, 1
                last = i == trits-1 and j == len(w)-2
                yield (2,)+(1,)*self.spacing, w[j+1]-int(last)
        yield (0, 0) + untriangle(pad(self.shape(MARK))), 1
        yield (0,), (self.length+self.mass)*trits-2


SEVEN = Template(
    7, 541, REGISTER, LINEAR,
    (27, 1, 30, 1, 103, 2, 34, 1, 6, 1, 171, 1, 2, 1, 89, 2, 37, 1, 83),
    NONLINEAR,
    (58, 1, 70, 1, 141, 1, 96, 1, 254, 2, 126, 2, 20, 1, 14, 1, 156, 1, 27),
)

EIGHT = Template(
    8, 1120, ((2, 0, 3, 0, 1, 1), (4, 0, 0, 2, 0, 1), (3, 1, 3), (4, 1, 2)),
    (24990,),
    (217, 1, 165, 2, 70, 1, 84, 1, 52, 2, 294, 2, 84, 2, 1, 2, 49, 1, 161),
    (16777,),
    (37, 2, 11, 2, 121, 2, 109, 2, 92, 1, 758, 1, 89, 1, 218, 1, 225, 1, 211, 1, 5, 1, 165),
)

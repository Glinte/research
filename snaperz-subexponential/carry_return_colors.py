"""Fredkin windows labelled by unmatched zeros. See carry-return-colors.md."""

from operator import neg

from carry_return_linear import first_nonzero
from carry_return_patterns import BinaryClocks, gate, tail
from level_history import Check


def blank(z, stack):
    return 0


def extend(stack, suffix_length, bits, color):
    """Prepend bits to a Dyck suffix. Its stack lists colors right to left."""
    zeros = (suffix_length+len(stack))//2
    for bit in reversed(bits):
        if bit:
            assert stack
            stack = stack[:-1]
        else:
            stack += (color(zeros, stack),)
            zeros += 1
    return stack


def widths(length, b):
    """Expand a uniform width or validate a sequence ending at the tape boundary."""
    if type(b) is int:
        if not 3 <= b <= length:
            raise ValueError('use a window between three and the tape length')
        return (b,)*(length-b+1)
    sizes = tuple(b)
    if (not sizes or any(type(x) is not int or x < 3 for x in sizes)
            or len(sizes)-1+sizes[-1] != length
            or any(abs(x-y) > 1 for x, y in zip(sizes, sizes[1:]))):
        raise ValueError('use adjacent widths differing by at most one, ending at the boundary')
    return sizes


def sweep(tape, b, color):
    row = list(tape)
    length = len(row)
    sizes = widths(length, b)
    stacks = [()]*(length+1)
    for i in range(length-1, sizes[0]-1, -1):
        stacks[i] = extend(stacks[i+1], length-i-1, tape[i:i+1], color)
    observed = set()
    for j in range(length-2):
        if j < len(sizes):
            end = j+sizes[j]
            observed.add((j, tuple(row[j:end]), stacks[end]))
        gate(row, j)
    return observed, tuple(row)


class Verify(Check):
    def __init__(self, words, n, b, color):
        super().__init__(words)
        self.sizes = widths(2*n, b)
        self.length = 2*n
        self.last = len(self.sizes)-1
        self.color = color

    def virtual(self, offers):
        return offers.items()

    def limit(self, start):
        """End of a vertical projection, exclusive."""
        a, c = max(0, start-2), min(start, self.last)
        return min(a+self.sizes[a], c+self.sizes[c]-2*(c < self.last))

    def equations(self, offers, ticks):
        w, last = self.w, self.last
        across, wrap = {}, {}
        for (j, pat, stack), x in self.virtual(offers):
            size = self.length-j-len(pat)
            if j:
                stop = self.sizes[j-1]-1
                longer = extend(stack, size, pat[stop:], self.color)
                across.setdefault((j, pat[:stop], longer), []).append(x)
            if j < last:
                moved = list(pat)
                gate(moved, 0)
                across.setdefault((j+1, tuple(moved[1:]), stack), []).append(self.image(x, neg))

            def project(bits, start):
                end = self.limit(j+start)-j
                rest = extend(stack, size, bits[end:], self.color)
                return j+start, bits[start:end], rest

            before = w.slice(x, 1, ticks)
            for i in range(0 if not j else 2, 3):
                wrap.setdefault(project(pat, i), []).append(before)
            out = tail(pat)
            after = self.image(w.slice(x, 0, ticks-1), neg)
            for i in range(3 if j == last else 1):
                wrap.setdefault(project(out, i), []).append(after)
        return (across, 0), (wrap, 1)

    def agree(self, first, offers, ticks):
        if {key for key, x in offers.items() if self.w.at(x, 0)} != first:
            return 0
        if ticks == 1:
            return 1
        good = ticks
        for equations, delay in self.equations(offers, ticks):
            for row in equations.values():
                good = min(good, first_nonzero(self.w, row) + delay)
                if good == 1:
                    return good
        return good

    def after(self, offers, index):
        bits = [None]*self.last
        for (j, pat, _), x in self.virtual(offers):
            if self.w.at(x, index):
                if j == self.last:
                    end = tail(pat)
                else:
                    bits[j] = pat[0]
        return tuple(bits) + end


class Colors(BinaryClocks):
    """A color is a function of zero rank from the right and the current stack."""

    verifier = Verify

    def frame(self, tape):
        return sweep(tape, self.b, self.color)

    def return_keys(self):
        return self.initial

    def packed(self, n, b=3, color=blank):
        if type(n) is not int or n < 1:
            raise ValueError('positive width required')
        self.reset()
        if n == 1:
            return dict(period=1, epsilon=0, pulses=1)
        self.b, self.color = widths(2*n, b), color
        tape = (1,)*n+(0,)*n
        self.initial, _ = self.frame(tape)
        self.verify = self.verifier(self.words, n, self.b, color)
        p = self.discover(tape)
        epsilon = 0
        if p % 2 == 0:
            data = {k: h.data for k, h in self.histories.items()}
            epsilon = self.verify.after(data, p//2-1)[-2]
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)

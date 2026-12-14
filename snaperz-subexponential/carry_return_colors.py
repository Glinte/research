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


def sweep(tape, b, color):
    row = list(tape)
    length = len(row)
    stacks = [()]*(length+1)
    for i in range(length-1, b-1, -1):
        stacks[i] = extend(stacks[i+1], length-i-1, tape[i:i+1], color)
    observed = set()
    for j in range(length-2):
        if j+b <= length:
            observed.add((j, tuple(row[j:j+b]), stacks[j+b]))
        gate(row, j)
    return observed, tuple(row)


class Verify(Check):
    def __init__(self, words, n, b, color):
        super().__init__(words)
        self.b = b
        self.last = 2*n-b
        self.color = color

    def equations(self, offers, ticks):
        w, b, last = self.w, self.b, self.last
        across, wrap = {}, {}
        for (j, pat, stack), x in offers.items():
            size = last-j
            if j:
                longer = extend(stack, size, pat[-1:], self.color)
                across.setdefault((j, pat[:-1], longer), []).append(x)
            if j < last:
                moved = list(pat)
                gate(moved, 0)
                across.setdefault((j+1, tuple(moved[1:]), stack), []).append(self.image(x, neg))

            def project(bits, start):
                end = start+b-2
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
        for (j, pat, _), x in offers.items():
            if self.w.at(x, index):
                if j == self.last:
                    end = tail(pat)
                else:
                    bits[j] = pat[0]
        return tuple(bits) + end


class Colors(BinaryClocks):
    """A color is a function of zero rank from the right and the current stack."""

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
        if type(b) is not int or not 3 <= b <= 2*n:
            raise ValueError('use a window between three and the tape length')
        self.b, self.color = b, color
        tape = (1,)*n+(0,)*n
        self.initial, _ = self.frame(tape)
        self.verify = Verify(self.words, n, b, color)
        p = self.discover(tape)
        j = min(2*n-b, 2*n-4)
        epsilon = 0
        if p % 2 == 0:
            for (i, pat, _), h in self.histories.items():
                if i == j and self.words.at(h.data, p//2):
                    epsilon = pat[2*n-2-j]
                    break
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)

"""Compressed adjacent rank-pair transfer in the alternating even sectors."""

from dataclasses import dataclass

from cut_time_anchor import EMPTY, Trace
from cut_time_excursions import DOWN, HOLD, STAY, UP
from cut_time_turns import _split

# As in the particle transfer convention, D increases position, U decreases it.
F, D, U, J = STAY, UP, DOWN, HOLD
X, Y = 4, 5  # XY stands for one independent choice between DU and JJ.
ALPHABET = "FDUJXY"


def pack(word):
    return Trace.pack(ALPHABET.index(c) for c in word)


def expand(trace):
    return "".join(ALPHABET[c] for c in trace)


def _rotate(word, phase):
    first, rest = _split(word, phase % word.length)
    return rest.then(first)


def _order(root):
    seen = set()
    todo = [root]
    while todo:
        node = todo.pop()
        if node in seen:
            continue
        if node.length <= 1 or node.left in seen and node.right in seen:
            seen.add(node)
            yield node
        else:
            todo.extend((node, node.right, node.left))


def _align(word):
    """Rotate to the start of one J run and replace each JJ by one delimiter."""
    starts = {}
    letters = {i: Trace.letter(i) for i in (D, U, J)}
    for node in _order(word):
        if node.length <= 1:
            if node.last not in letters:
                raise ValueError("expected a nonempty native word in D, U, J")
            starts[node] = (node.last, None)
        else:
            a, at = starts[node.left]
            b, bt = starts[node.right]
            if at is None:
                if node.left.last != J and b == J:
                    at = node.left.length
                elif bt is not None:
                    at = node.left.length + bt
            starts[node] = a, at
    first, start = starts[word]
    if first == J and word.last != J:
        start = 0
    if start is None:
        raise ValueError("need a moving profile with a J")
    shifted = _rotate(word, start)
    # Store both potential incoming parities for an unfinished pair.
    pairs = {}
    for node in _order(shifted):
        for pending in (False, True):
            if node.length == 1:
                if node.last == J:
                    row = (letters[J] if pending else EMPTY, not pending)
                else:
                    row = None if pending else (letters[node.last], False)
            else:
                left = pairs[node.left, pending]
                right = pairs[node.right, left[1]] if left else None
                row = (left[0].then(right[0]), right[1]) if right else None
            pairs[node, pending] = row
    result = pairs[shifted, False]
    if not result or result[1]:
        raise ValueError("every J run must be even")
    return start, result[0]


@dataclass(frozen=True)
class Motion:
    """Statistics of a D,U word, including both endpoint positions."""

    length: int = 0
    delta: int = 0
    leading: int = 0
    trailing: int = 0
    peak: int = 0
    visits: int = 1

    def then(self, other):
        left = self.peak
        right = self.delta + other.peak
        peak = max(left, right)
        visits = ((self.visits if left == peak else 0)
                  + (other.visits if right == peak else 0)
                  - (self.delta == peak))
        return Motion(self.length + other.length, self.delta + other.delta,
                      self.leading + (other.leading if self.leading == self.length else 0),
                      other.trailing + (self.trailing if other.trailing == other.length else 0),
                      peak, visits)


@dataclass(frozen=True)
class Blocks:
    """Outputs use the aligned time origin at the beginning of a JJ block."""

    odd: Trace = EMPTY
    pattern: Trace = EMPTY
    delta: int = 0
    peak: int = 0
    slots: int = 0
    peak_slots: int = 0
    plain: int = 0

    @classmethod
    def from_gap(cls, w):
        a, b = w.leading, w.trailing
        h, rem = divmod(w.length-a-b, 2)
        if rem or w.peak != a or w.peak != w.delta+b or w.visits != 1 + (h > 0):
            raise ValueError("invalid shape between J pairs")
        up, down, held = Trace.letter(D), Trace.letter(U), Trace.letter(J)
        if not h:
            odd = held.then(up.repeat(a)).then(held).then(down.repeat(b))
            pattern = up.repeat(a).then(held.repeat(2)).then(down.repeat(b))
        else:
            left, right = up.repeat(a+1), down.repeat(b+1)
            odd = held.then(left).then(Trace.letter(F).repeat(2*h-1)).then(right)
            pattern = left.then(Trace.pack((X, Y)).repeat(h)).then(right)
        return cls(odd, pattern, a-b, a, h, h, int(not h))

    def then(self, other):
        top = max(self.peak, self.delta + other.peak)
        count = ((self.peak_slots if self.peak == top else 0)
                 + (other.peak_slots if self.delta+other.peak == top else 0))
        return Blocks(self.odd.then(other.odd), self.pattern.then(other.pattern),
                      self.delta+other.delta, top, self.slots+other.slots, count,
                      self.plain+other.plain)


@dataclass(frozen=True)
class _Piece:
    """Partial motion runs before the first and after the last delimiter."""

    first: Motion
    inside: Blocks = Blocks()
    last: Motion | None = None

    def then(self, other):
        if self.last is None:
            return _Piece(self.first.then(other.first), other.inside, other.last)
        if other.last is None:
            return _Piece(self.first, self.inside, self.last.then(other.first))
        middle = Blocks.from_gap(self.last.then(other.first))
        return _Piece(self.first, self.inside.then(middle).then(other.inside), other.last)


@dataclass(frozen=True)
class Plan:
    phase: int
    blocks: Blocks

    def odd(self):
        return _rotate(self.blocks.odd, -self.phase)

    def candidates_mod(self, modulus):
        """Number of distinct next-pair profiles reaching contact, modulo modulus."""
        a, b = self.blocks.slots, self.blocks.peak_slots
        return (pow(2, a, modulus)-pow(2, a-b, modulus)) % modulus

    def terminal(self):
        """Unique J-free right profile and visits, or None when impossible."""
        if self.blocks.plain or not self.blocks.peak_slots:
            return None
        values = {}
        for node in _order(self.blocks.pattern):
            if node.length == 1:
                values[node] = Trace.letter({X: D, Y: U}.get(node.last, node.last))
            else:
                values[node] = values[node.left].then(values[node.right])
        return _rotate(values[self.blocks.pattern], -self.phase), self.blocks.peak_slots

    def accepts(self, target):
        """Check an explicit candidate, restoring the input time origin."""
        if len(target) != self.blocks.pattern.length:
            return False
        aligned = target[self.phase:] + target[:self.phase]
        steps = peak = 0
        for i, t in enumerate(self.blocks.pattern):
            if t == X:
                if aligned[i:i+2] not in ("DU", "JJ"):
                    return False
            elif t != Y and ALPHABET[t] != aligned[i]:
                return False
            steps += (aligned[i] == "D") - (aligned[i] == "U")
            peak = max(peak, steps)
        return peak == self.blocks.peak+2


def compile_plan(word):
    """Compute an adjacent-pair template without expanding the input program.

    The word describes one complete period at a contacting even rank of a
    native source. A J-free word cannot be continued to another contacting pair.
    """
    phase, reduced = _align(word)
    pieces = {}
    leaves = {D: _Piece(Motion(1, 1, 1, 0, 1, 1)), U: _Piece(Motion(1, -1, 0, 1)),
              J: _Piece(Motion(), last=Motion())}
    for node in _order(reduced):
        pieces[node] = (leaves[node.last] if node.length == 1 else
                        pieces[node.left].then(pieces[node.right]))
    root = pieces[reduced]
    blocks = root.inside.then(Blocks.from_gap(root.last))
    if blocks.delta:
        raise ValueError("profile is not periodic")
    return Plan(phase, blocks)

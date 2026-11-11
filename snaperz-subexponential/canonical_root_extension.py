"""Conditional canonical extensions from supplied terminal-word programs.

Authenticity of the supplied canonical history is a premise. No orbit is
constructed here. The single-exception criterion is exact on that premise.
"""
from __future__ import annotations
from dataclasses import dataclass


def charge(work, key, amount=1):
    if work is not None:
        work[key] = work.get(key, 0) + amount


@dataclass(frozen=True, slots=True)
class RunSummary:
    length: int = 0
    ones: int = 0
    runs: int = 0
    odd_runs: int = 0
    first_run: int = 0
    last_run: int = 0
    prefix_ones: int = 0
    suffix_ones: int = 0
    prefix_zeros: int = 0
    suffix_zeros: int = 0
    max_run: int = 0

    @staticmethod
    def bit(value):
        if value == 0:
            return RunSummary(length=1, prefix_zeros=1, suffix_zeros=1)
        if value == 1:
            return RunSummary(1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1)
        raise ValueError('binary symbol required')

    def then(self, other):
        a, b = self, other
        if not a.length:
            return b
        if not b.length:
            return a
        merge = bool(a.suffix_ones and b.prefix_ones)
        odd = a.odd_runs + b.odd_runs
        if merge:
            odd -= 2 * ((a.suffix_ones & 1) and (b.prefix_ones & 1))
        first = b.first_run if not a.runs else a.first_run
        if merge and a.runs == 1:
            first += b.prefix_ones
        last = a.last_run if not b.runs else b.last_run
        if merge and b.runs == 1:
            last += a.suffix_ones
        return RunSummary(
            a.length+b.length, a.ones+b.ones, a.runs+b.runs-merge, odd,
            first, last,
            a.length+b.prefix_ones if a.ones == a.length else a.prefix_ones,
            b.length+a.suffix_ones if b.ones == b.length else b.suffix_ones,
            a.length+b.prefix_zeros if a.ones == 0 else a.prefix_zeros,
            b.length+a.suffix_zeros if b.ones == 0 else b.suffix_zeros,
            max(a.max_run, b.max_run, a.suffix_ones+b.prefix_ones))


@dataclass(frozen=True, slots=True, eq=False)
class Word:
    summary: RunSummary
    bit: int | None = None
    left: Word | None = None
    right: Word | None = None

    def bit_at(self, index):
        if type(index) is not int or not 0 <= index < self.summary.length:
            raise ValueError('index outside supplied word')
        node = self
        while node.bit is None:
            assert node.left is not None and node.right is not None
            if index < node.left.summary.length:
                node = node.left
            else:
                index -= node.left.summary.length
                node = node.right
        return node.bit

    def materialize(self, limit):
        if type(limit) is not int or limit < 0 or self.summary.length > limit:
            raise ValueError('explicit word exceeds materialization limit')
        answer, stack = [], [self]
        while stack:
            node = stack.pop()
            if not node.summary.length:
                continue
            if node.bit is not None:
                answer.append(node.bit)
            else:
                stack.extend((node.right, node.left))
        return tuple(answer)

    def dag_size(self):
        seen, stack = set(), [self]
        while stack:
            node = stack.pop()
            if node in seen:
                continue
            seen.add(node)
            if node.left is not None:
                stack.extend((node.left, node.right))
        return len(seen)


class WordFactory:
    def __init__(self, work=None):
        self.work = work
        self.empty = Word(RunSummary())
        self.bits = (Word(RunSummary.bit(0), 0), Word(RunSummary.bit(1), 1))
        charge(work, 'word_nodes_created', 3)

    def concat(self, left, right):
        if not left.summary.length:
            return right
        if not right.summary.length:
            return left
        charge(self.work, 'word_nodes_created')
        charge(self.work, 'summary_joins')
        return Word(left.summary.then(right.summary), left=left, right=right)

    def repeat(self, word, count):
        if type(count) is not int or count < 0:
            raise ValueError('nonnegative repetition count required')
        answer, power = self.empty, word
        while count:
            if count & 1:
                answer = self.concat(answer, power)
            count //= 2
            if count:
                power = self.concat(power, power)
        return answer

    def join(self, words):
        level = list(words)
        while len(level) > 1:
            level = [self.concat(level[i], level[i+1]) if i+1 < len(level)
                     else level[i] for i in range(0, len(level), 2)]
        return level[0] if level else self.empty

    def from_runs(self, runs):
        blocks = []
        for bit, count in runs:
            if type(bit) is not int or bit not in (0, 1):
                raise ValueError('binary symbol required')
            blocks.append(self.repeat(self.bits[bit], count))
        return self.join(blocks)

    def from_bits(self, bits):
        runs = []
        for bit in bits:
            if type(bit) is not int or bit not in (0, 1):
                raise ValueError('binary symbol required')
            charge(self.work, 'input_bits_read')
            if runs and runs[-1][0] == bit:
                runs[-1] = (bit, runs[-1][1]+1)
            else:
                runs.append((bit, 1))
        return self.from_runs(runs)


def cumulative_parity(word, factory):
    """Compile both incoming parity states once per supplied DAG node."""
    compiled, stack = {}, [(word, False)]
    while stack:
        node, ready = stack.pop()
        if node in compiled:
            continue
        if not node.summary.length:
            compiled[node] = (factory.empty, factory.empty)
        elif node.bit is not None:
            compiled[node] = (factory.bits[node.bit], factory.bits[1-node.bit])
        elif not ready:
            stack.extend(((node, True), (node.right, False), (node.left, False)))
            continue
        else:
            a, b = compiled[node.left], compiled[node.right]
            parity = node.left.summary.ones & 1
            compiled[node] = tuple(factory.concat(a[s], b[s ^ parity])
                                   for s in (0, 1))
            charge(factory.work, 'transducer_joins', 2)
        charge(factory.work, 'transducer_nodes')
    return compiled[word][0]


def extension_multiplier(summary):
    """Return 1/2 for the exact run criterion, or None when it fails."""
    if summary.runs == 1:
        return 1+(summary.ones & 1)
    if (summary.runs >= 2 and summary.odd_runs == 2
            and summary.first_run & 1 and summary.last_run & 1):
        return 1
    return None


@dataclass(frozen=True, slots=True)
class Extension:
    width: int
    word: Word
    multiplier: int

    @property
    def period(self):
        return self.word.summary.length

    @property
    def terminal_visits(self):
        return self.word.summary.ones

    @property
    def pulses(self):
        return (1+(self.terminal_visits & 1))*self.period-self.width+1


def extend_canonical(width, word, factory=None):
    """Extend a supplied genuine canonical history, or return None.

    Ramp checks reject malformed inputs but do not certify authenticity.
    Failure means multiple changed arrows, not failure of a numerical
    adjacent-period formula or of canonical membership.
    """
    if type(width) is not int or width < 2:
        raise ValueError('source width at least two required')
    s = word.summary
    if s.prefix_zeros != width-1 or s.suffix_zeros != width-2:
        raise ValueError('word does not have the canonical terminal ramps')
    q = extension_multiplier(s)
    if q is None:
        return None
    if factory is None:
        factory = WordFactory()
    repeated = factory.concat(word, word) if q == 2 else word
    output = factory.concat(factory.bits[0], cumulative_parity(repeated, factory))
    assert output.summary.length == q*s.length+1
    assert output.summary.prefix_zeros == width
    assert output.summary.suffix_zeros == width-1
    return Extension(width+1, output, q)

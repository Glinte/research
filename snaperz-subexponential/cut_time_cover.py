"""Compose through paths and their exact block words at a native pair lift."""

from dataclasses import dataclass, replace

from cut_time_register import scatter


@dataclass(frozen=True)
class Block:
    """JJ, left rises, primitive arch, right falls. Heights are sites."""

    peak: int
    left: int
    half: int
    right: int

    @property
    def ticks(self):
        return 2+self.left+2*self.half+self.right


@dataclass(frozen=True, eq=False)
class Word:
    """A concatenation grammar with powers of single blocks at its leaves."""

    length: int = 0
    ticks: int = 0
    peak: int = -1
    symbol: Block | None = None
    children: tuple = ()

    @classmethod
    def run(cls, block, count=1):
        if not count:
            return EMPTY
        return cls(count, count*block.ticks, block.peak, block)

    def then(self, other):
        if not self.length:
            return other
        if not other.length:
            return self
        return Word(self.length+other.length, self.ticks+other.ticks,
                    max(self.peak, other.peak), None, (self, other))

    def __iter__(self):
        todo = [self]
        while todo:
            node = todo.pop()
            if node.symbol is None:
                todo.extend(reversed(node.children))
            else:
                for _ in range(node.length):
                    yield node.symbol


EMPTY = Word()


@dataclass(frozen=True)
class End:
    """One end of the upper primitive arch crossing a gap between active blocks."""

    level: int
    slope: int
    ticks: int

    def add(self, gap):
        return replace(self, ticks=self.ticks+gap)

    def close(self, other):
        assert self.level == other.level and not (self.ticks+other.ticks) % 2
        return Word.run(Block(self.level+1, self.slope,
                              (self.ticks+other.ticks)//2, other.slope))


@dataclass(frozen=True)
class Path:
    head: End
    inside: Word
    tail: End

    def then(self, other):
        bridge = self.tail.close(other.head)
        return Path(self.head, self.inside.then(bridge).then(other.inside), other.tail)

    def loop(self):
        return self.inside.then(self.tail.close(self.head))


@dataclass(frozen=True)
class Transfer:
    """At most two active paths. Every level above peak+1 passes unchanged."""

    peak: int
    ticks: int
    paths: tuple

    @classmethod
    def one(cls, block):
        h = block.peak
        paths = []
        for i in (1, 2):
            start = h+i-1
            stop = scatter(start, h, block.half)
            if stop is None:
                continue
            j = stop-h+1
            count = (block.half+1-i)//3
            word = Word.run(Block(h+2, 1, 1, 1), count)
            paths.append(Path(End(start, i-1, block.left+i), word,
                              End(stop, j-1, block.right+j)))
        return cls(h, block.ticks, tuple(paths))

    def then(self, other):
        paths = []
        for p in self.paths:
            if p.tail.level >= other.peak+2:
                paths.append(replace(p, tail=p.tail.add(other.ticks)))
            for q in other.paths:
                if p.tail.level == q.head.level:
                    paths.append(p.then(q))
        for q in other.paths:
            if q.head.level >= self.peak+2:
                paths.append(replace(q, head=q.head.add(self.ticks)))
        assert len(paths) <= 2
        return Transfer(max(self.peak, other.peak), self.ticks+other.ticks, tuple(paths))

    def repeat(self, count):
        """Binary powers, assuming the block boundaries line up."""
        if type(count) is not int or count < 1:
            raise ValueError("need a positive repetition count")
        result = self
        for bit in bin(count)[3:]:
            result = result.then(result)
            if bit == "1":
                result = result.then(self)
        return result

    def covers(self):
        """Yield (period multiplier, upper word) for each erodible extension."""
        paths = {p.head.level: p for p in self.paths}
        seen = set()
        for start, p in paths.items():
            if start in seen:
                continue
            multiplier = 1
            if p.tail.level != start:
                q = paths.get(p.tail.level)
                if q is None or q.tail.level != start:
                    continue
                seen.add(q.head.level)
                p = p.then(q)
                multiplier = 2
            word = p.loop()
            assert word.ticks == self.ticks*multiplier
            if word.peak == self.peak+2:
                yield multiplier, word


def summarize(word):
    """Compile a nonempty grammar once per distinct node."""
    if not word.length:
        raise ValueError("need at least one block")
    table = {}
    todo = [word]
    while todo:
        node = todo.pop()
        if node in table:
            continue
        if node.symbol is not None:
            table[node] = Transfer.one(node.symbol).repeat(node.length)
        else:
            x, y = node.children
            if x in table and y in table:
                table[node] = table[x].then(table[y])
            else:
                todo.extend((node, y, x))
    return table[word]

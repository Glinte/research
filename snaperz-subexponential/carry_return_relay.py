"""Variable local encodings and automatic layout search. See carry-return-relay.md."""

from collections import Counter
from typing import NamedTuple

from carry_return_colors import Colors, Verify, blank, extend


MODES = ('wall', '01', '00', 'both')


class Tile(NamedTuple):
    j: int
    width: int = 3
    mode: str = ''

    @property
    def size(self):
        return 3 if self.mode else 1

    def forward(self, n, record):
        j, (a, b, _), stack = record
        if a:
            return False
        if self.mode == 'wall':
            tail_mass = (2*n-j-3-len(stack))//2
            prefix = n-sum(record[1])-tail_mass
            return b and 2*prefix-j == 1
        return self.mode == 'both' or self.mode == ('01' if b else '00')


def layout(length, excluded, modes=MODES):
    """A path of compatible local choices avoiding all excluded tiles."""
    paths = {}
    for j in range(length-3, -1, -1):
        for width in range(3, length-j+1):
            options = [Tile(j, width)]
            if width == 3 and j+5 <= length:
                options.extend(Tile(j, 3, mode) for mode in modes)
            for tile in options:
                if tile in excluded:
                    continue
                end = j+tile.size
                if end-1+width == length:
                    paths[j, width] = tile, None
                    break
                after = next(((end, w) for w in range(width-1, width+2)
                              if (end, w) in paths), None)
                if after is not None:
                    paths[j, width] = tile, after
                    break

    path = next(((0, w) for w in range(3, length+1) if (0, w) in paths), None)
    if path is None:
        return None
    tiles = []
    while path:
        tile, path = paths[path]
        tiles.append(tile)
    return tuple(tiles)


def relay(n, tiles, frame):
    """Suppress both sending windows on a qualifying pair, flag the receiver."""
    records = {key[0]: key for key in frame}
    for tile in tiles:
        j = tile.j
        if tile.mode and tile.forward(n, records[j]):
            _, (_, b, _), _ = records.pop(j)
            del records[j+1]
            records[j+2] += (b,)
    return set(records.values())


class RelayVerify(Verify):
    def virtual(self, offers):
        """Recover each ordinary window as a sum of the exposed indicators."""
        for key, word in offers.items():
            yield key[:3], word
            if len(key) == 4:
                j, (u, v, e), stack, b = key
                c, d = (v, u) if b else (u, v)
                size = self.length-j-3
                second = extend(stack, size, (e,), self.color)
                first = extend(second, size+1, (d,), self.color)
                yield (j-1, (b, c, d), second), word
                yield (j-2, (0, b, c), first), word


class Over(Exception):
    pass


class Relay(Colors):
    """Eliminate an intrinsic local option after a history budget overrun."""

    verifier = RelayVerify

    def __init__(self, initial_budget=128):
        if type(initial_budget) is not int or initial_budget < 1:
            raise ValueError('use a positive budget')
        self.initial_budget = initial_budget

    def frame(self, tape):
        ordinary, after = super().frame(tape)
        return relay(len(tape)//2, self.tiles, ordinary), after

    def put(self, first, ticks):
        super().put(first, ticks)
        if self.budget is not None:
            counts = Counter()
            for key, h in self.histories.items():
                tile = self.owner[key[0]]
                counts[tile] += 1
                if counts[tile] > self.budget or len(h.anchor) > self.budget:
                    raise Over(tile)

    def try_layout(self, n, tiles, color):
        self.attempts += 1
        self.tiles = tuple(tiles)
        self.owner = []
        for tile in self.tiles:
            if tile.j != len(self.owner) or (tile.mode and
                    (tile.mode not in MODES or tile.width != 3)):
                raise ValueError('invalid relay layout')
            self.owner.extend([tile]*tile.size)
        return super().packed(n, tuple(t.width for t in self.owner), color)

    def packed(self, n, color=blank, tiles=None):
        if type(n) is not int or n < 1:
            raise ValueError('positive width required')
        self.attempts = self.doublings = 0
        self.budget = None
        if n == 1:
            return self.try_layout(n, (), color)
        if tiles is not None:
            return self.try_layout(n, tiles, color)
        self.budget = self.initial_budget
        excluded = set()
        while True:
            plan = layout(2*n, excluded)
            if plan is None:
                excluded.clear()
                self.budget *= 2
                self.doublings += 1
                continue
            try:
                return self.try_layout(n, plan, color)
            except Over as e:
                excluded.add(e.args[0])

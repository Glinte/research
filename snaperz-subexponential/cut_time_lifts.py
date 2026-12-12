"""Count all ordinary lifts by projection lifetime and preceding terminal parity."""

from collections import Counter
from functools import cache
from math import comb

from controlled_peak import positions
from cut_time_anchor import EMPTY
from snaperz import states, sweep
from two_cut import TailMap


def _maxima(root):
    values = {}
    todo = [root]
    while todo:
        node = todo.pop()
        if node in values:
            continue
        if node.length <= 1:
            values[node] = node.last
        elif node.left in values and node.right in values:
            values[node] = max(values[node.left], values[node.right])
        else:
            todo.extend((node, node.right, node.left))
    return values


def _chunk(root, start, c, maxima):
    """Maximal substring beginning at start and staying at positions <= c."""
    word = EMPTY
    todo = [root]
    while todo:
        node = todo.pop()
        if start >= node.length:
            start -= node.length
        elif not start and maxima[node] <= c:
            word = word.then(node)
        elif node.length == 1:
            break
        else:
            todo.extend((node.right, node.left))
    return word


def _at(root, i):
    while root.length > 1:
        if i < root.left.length:
            root = root.left
        else:
            i -= root.left.length
            root = root.right
    return root.last


def _transfer(chunk, width, c):
    """Active partial injection, including the first rejection offset."""
    maps = {}
    letters = [TailMap.letter(width, bit) for bit in (0, 1)]
    todo = [chunk]
    while todo:
        node = todo.pop()
        if node in maps:
            continue
        if not node.length:
            maps[node] = letters[0].power(0)
        elif node.length == 1:
            maps[node] = letters[int(node.last == c)]
        elif node.left in maps and node.right in maps:
            maps[node] = maps[node.left].then(maps[node.right])
        else:
            todo.extend((node, node.right, node.left))
    return maps[chunk].table


def _ordinary_parities(width, ticks):
    """Terminal parity of each ordinary path indexed by its final state."""
    if width == 0:
        return {(): 0}
    if width == 1:
        return {(1,): ticks % 2}
    power = TailMap.letter(width, 1).power(ticks)
    return {entry.state: entry.terminal % 2 for entry in power.table.values()}


def _forests(number, mass):
    """Coefficient of z^mass in the number-th power of the Catalan series."""
    if not number:
        return int(not mass)
    return number * comb(number + 2*mass, mass) // (number + 2*mass)


def _merge(v, z):
    first = v[1:] + (0,)
    return sweep((first[0] + 1,) + first[1:] + z)


def census(lower, added, driver):
    """Count all lifts by (number of agreeing steps, terminal XOR on those steps).

    The driver is the promised positive-time lower last-position program.
    Length driver.length means the lift agrees over the entire supplied program.
    """
    r = positions(lower)[-1]
    if type(added) is not int or added < 1:
        raise ValueError("positive added mass required")
    mass = len(lower)
    budget = added + 1
    maxima = _maxima(driver)
    out = Counter()
    ordinary = cache(_ordinary_parities)

    @cache
    def free(number, room, ticks):
        # The final passive factor supplies the entire terminal trace.
        counts = [0, 0]
        for j in range(room + 1):
            copies = _forests(number-1, room-j)
            if copies:
                for bit in ordinary(j, ticks).values():
                    counts[bit] += copies
        return counts

    for first in range(r, mass):
        widths = [budget] if first == mass-1 else range(2, budget+1)
        active = Counter((v, 0) for w in widths for v in states(w)
                         if first == r or v[0] == 1)
        start = 0
        for c in range(first, mass):
            if not active:
                break
            deficit = mass-1-c
            chunk = _chunk(driver, start, c, maxima)
            stop = start + chunk.length
            following = Counter()
            tables = {}
            for (v, bit), copies in active.items():
                width = len(v)
                room = budget-width
                if width not in tables:
                    tables[width] = _transfer(chunk, width, c)
                row = tables[width][v]
                ticks = start + row.accepted
                if not deficit:
                    bit ^= row.terminal % 2
                if ticks < stop:
                    # A pull on a shared pile. Only further falls can agree.
                    last = c
                    tail = row.state[1:]
                    while ticks < stop and _at(driver, ticks) == last-1:
                        last -= 1
                        ticks += 1
                        if not deficit:
                            tail = sweep(tail)
                            bit ^= tail[-1]
                elif stop < driver.length and row.state[0] == 1:
                    # The next letter increases the anchor and absorbs one tree.
                    if deficit == 1:
                        for z, previous in ordinary(room, stop).items():
                            y = _merge(row.state, z)
                            following[y, previous ^ y[-1]] += copies
                    else:
                        for j in range(room+1):
                            for z in states(j):
                                following[_merge(row.state, z), 0] += copies
                    continue
                if deficit:
                    for parity, count in enumerate(free(deficit, room, ticks)):
                        if count:
                            out[ticks, parity] += copies * count
                else:
                    out[ticks, bit] += copies
            active = following
            start = stop + 1
    return out

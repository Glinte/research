"""Compare separate particle words with the tiles at a single path vertex."""

import unittest
from collections import deque
from itertools import product

import path_history
import rank_history
import snaperz
from path_history import Tile
from rank_history import BLANK, D, F, FAR, J, NESTED, OUTER, U, VISIT, Visit
from test_rank_history import trace


def decode_vertex(tiles, x, final_y):
    """Two finite-state passes, with a lookahead on principal visits."""
    at_site = x == 0
    previous_control = 0
    principal, auxiliary = [], []
    for g, d, c in tiles:
        if at_site:
            m = U if not d else F if not g else J if c else D
            principal.append((m, c))
            if m == U and not c:
                auxiliary.append(len(principal)-1)
        elif not c:
            auxiliary.append("V" if previous_control else "B")
        previous_control = g
        at_site = d
    visits = []
    for i, (m, tied) in enumerate(principal):
        if tied:
            gap = 0
        elif m in (U, F):
            returns_tied = principal[i+1][1] if i+1 < len(principal) else final_y <= x+1
            gap = 1 if returns_tied else FAR
        else:
            gap = FAR if visits and (visits[-1].move == D or visits[-1].right == FAR) else 1
        visits.append(Visit(m, gap, 0))
    letters = []
    for z in auxiliary:
        if isinstance(z, int):
            letters.append(OUTER if visits[z].right == 1 else NESTED)
        else:
            letters.append(VISIT if z == "V" else BLANK)
    return visits, letters


def rebuild_vertex(records, i, x, end):
    """Merge three actual words, addressing ranks from zero in Python."""
    own = deque(records.get((i, x), []))
    aux = deque(records.get((i, x, "arc"), []))
    side = deque()
    previous = Visit(U if x else J, 0, 0)
    for c in records.get((i+1, x), []):
        if rank_history.arriving_gap(previous):
            side.append(c.move)
        previous = c
    tiles = []
    mode = "side" if x else "own"
    while own or aux or side:
        if mode == "own":
            c = own.popleft()
            m, r = c.move, c.right
            tiles.append(Tile(int(m != F), int(m != U), int(not r)))
            if m == U:
                if r:
                    opener = aux.popleft()
                    assert opener == (OUTER if r == 1 else NESTED)
                mode = "aux" if r else "side"
        elif mode == "aux":
            current = aux.popleft()
            assert current in (VISIT, BLANK)
            closes = aux[0] in (OUTER, NESTED) if aux else not (end[i] < x < end[i+1])
            first = aux[0] == VISIT if aux else end[i] == x-1
            tiles.append(Tile(int(not closes and first), int(closes), 0))
            if closes:
                mode = "own"
        else:
            m = side.popleft()
            tiles.append(Tile(int(m == U), int(m in (D, J)), 1))
            if m in (D, J):
                mode = "own"
    return tiles


class TileTransfer(unittest.TestCase):
    def test_packed(self):
        for n in range(2, 24):
            period = snaperz.reference_count(n)["period"]
            steps = {0, 1, period//3, period//2, period-1, period}
            words = {}
            bits = (1,)*n + (0,)*n
            for t in range(period+1):
                if t:
                    bits, events = path_history.sweep(bits, trim=True)
                    for key, tile in events.items():
                        words.setdefault(key, []).append(tile)
                if t not in steps:
                    continue
                path, records = trace(n, t, "blanks")
                end = path[-1]
                for i in range(n-1):
                    for x in range(i+1):
                        tiles = words.get((i+1+x, i+1), [])
                        own, aux = decode_vertex(tiles, x, end[i+1])
                        self.assertEqual(own, records.get((i, x), []))
                        self.assertEqual(aux, records.get((i, x, "arc"), []))
                        self.assertEqual(tiles, rebuild_vertex(records, i, x, end))
                for x in range(n):
                    terminal = [Visit(U if not z.sent else D if z.output else F, 0, 0)
                                for z in words.get((n-1+x, n-1), []) if z.right]
                    self.assertEqual(terminal, records.get((n-1, x), []))

    def test_three_local_inputs(self):
        blocks = {}
        for a, b, c in product(range(2), repeat=3):
            z, x, y = 6, 7, 8
            motions = ("DU" + "DJU"*a + "UUD" + "F"*b + "UD" + "F"*(1-b)
                       + "UDDDUUJ" + "U"*(4+c) + "D"*(4+c) + "JD")
            words, tiles = {}, []
            for m in motions:
                target = x-(m == "U")-2*(m == "F")
                p = z-1 if target == z-1 else z-2 if target == z < x else z
                prefix = (0,)+(1,)*7 if p == 0 else (0,)*(9-p) + tuple(range(1, p))
                positions = prefix + (z, x, y)
                self.assertEqual(len(positions), 11)
                self.assertEqual(tuple(sorted(positions)), positions)
                self.assertTrue(all(0 <= q <= i for i, q in enumerate(positions)))
                after, visits = rank_history.sweep(positions)
                self.assertEqual(after[7:9], (p, target))
                self.assertEqual(visits[9, x].move, {"U": U, "D": D, "J": J, "F": F}[m])
                for key, letter in rank_history.arc_letters(visits, True).items():
                    if key[0] >= 8:
                        words.setdefault(key, []).append(letter)
                ones = {i+j for i, j in enumerate(positions)}
                bits = tuple(int(i in ones) for i in range(22))
                _, events = path_history.sweep(bits)
                if (17, 10) in events:
                    tiles.append("".join(map(str, events[17, 10])))
                z, x, y = after[8:]
            self.assertEqual((z, x, y), (6, 7, 8))
            expected = (["110"]*(1+a) + ["100", "000"] + ["100"]*(1+b) + ["000"]
                        + ["100"]*(2-b) + ["000", "100", "010", "110", "101"]
                        + ["001"]*(7+2*c) + ["101", "011"])
            self.assertEqual(tiles, expected)
            self.assertEqual([(v.move, v.right) for v in words[9, 7]],
                             [(D, 1)] + [(D, FAR)]*a + [(U, FAR), (D, FAR), (U, 0)])
            self.assertEqual(words[9, 7, "arc"],
                             [NESTED, VISIT, BLANK] + [VISIT]*(1+b)
                             + [BLANK] + [VISIT]*(2-b) + [BLANK, VISIT])
            self.assertEqual([v.move for v in words[10, 7]], [U] + [F]*(7+2*c) + [U, D])
            blocks[a, b, c] = words
        for key in set().union(*blocks.values()):
            changes = set()
            for bits, words in blocks.items():
                for i in range(3):
                    other = tuple(v ^ (i == j) for j, v in enumerate(bits))
                    if words.get(key) != blocks[other].get(key):
                        changes.add(i)
            self.assertLessEqual(len(changes), 1, key)


if __name__ == "__main__":
    unittest.main()

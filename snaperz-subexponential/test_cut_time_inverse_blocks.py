import unittest
from itertools import product

from cut_time_inverse_blocks import Group, count, groups
from cut_time_native_blocks import compile_plan, pack
from native_arch import _adjacent, _profile


def profiles(length):
    for letters in product("DUJ", repeat=length):
        word = "".join(letters)
        try:
            trace = _profile(word)
        except ValueError:
            continue
        yield word, trace


class InverseBlocksTests(unittest.TestCase):
    def test_local_pairs(self):
        for length in range(2, 11, 2):
            candidates = list(profiles(length))
            powers = {}
            for word, trace in candidates:
                packet = pack(word)
                matches = []
                for v, h in candidates:
                    if _adjacent(v, word, h, trace):
                        if v not in powers:
                            powers[v] = 3**compile_plan(pack(v)).blocks.plain
                        matches.append((max(h), powers[v]))
                for rank in (2, 4, 6):
                    if max(trace) > rank+2:
                        continue
                    expect = [w for k, w in matches if k <= rank]
                    self.assertEqual(count(rank, packet, 1000003), len(expect))
                    self.assertEqual(count(rank, packet, 1000003, 3), sum(expect))

    def test_ambiguous(self):
        word = "DDDUUUDJJU"
        for i in range(len(word)):
            packet = pack(word[i:]+word[:i])
            self.assertEqual(groups(4, packet),
                             {(2, Group(2, 2, 2, True)): 1,
                              (2, Group(1, 2, 1, False)): 1})
            self.assertEqual(count(4, packet, 101, 42), 43)
        n = 10**80+5
        self.assertEqual(count(4, packet.repeat(n), 100003, 5), pow(6, n, 100003))

    def test_long_primitive(self):
        n = 10**120+7
        word = pack("DD").then(pack("DU").repeat(n)).then(pack("UU"))
        self.assertEqual(count(4, word, 99991), pow(2, n-2, 99991))

    def test_invalid(self):
        for word in ("X", "F", "DUU", ""):
            with self.assertRaises(ValueError):
                groups(4, pack(word))
        self.assertEqual(count(4, pack("DU"), 7), 0)

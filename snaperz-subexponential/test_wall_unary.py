"""What can be read from a chain of pulls in a single wall return?"""

import unittest
from collections import Counter
from itertools import product

from peak_gap_code import decode
from wall_schedule import Schedule
from wall_stacks import Stacks


def patterns(d):
    """The marks in order from the head outwards, omitting the head."""
    for tail in product((0, 1), repeat=d-1):
        word = (1,)+tail
        if all(a or b for a, b in zip(word, tail)):
            yield word


def check_chain(test, mass, address):
    """Construct a wall state, then use physical sweeps for the whole tree."""
    bits = (1,)+tuple(b for u in address for b in (0,)*u+(1,))
    prefix = decode(bits)
    state = prefix+(mass-sum(prefix),)
    schedule = Schedule()
    top = schedule.arc(state)
    for digit in reversed(address):
        child, = schedule.children[state]
        test.assertEqual(sum(state)-sum(child), digit)
        test.assertEqual(schedule.returns[state].outside, 4-digit)
        state = child
    test.assertEqual(state, (1, mass-sum(address)-1))
    test.assertEqual(schedule.children[state], ())
    return top


class UnaryTest(unittest.TestCase):
    def test_all_patterns(self):
        prev, count = 0, 1
        for d in range(1, 12):
            words = list(patterns(d))
            prev, count = count, prev+count
            self.assertEqual(len(words), count)
            for word in words:
                address = tuple(2*b for b in word)
                for mass in {3*d+2, d+2+sum(address)}:
                    check_chain(self, mass, address)

    def test_same_boundary(self):
        wall = Stacks()
        groups = Counter()
        for word in patterns(10):
            if word[-1]:
                address = tuple(2*b for b in word)
                address += (0,) if wall.birth(address)[1] else (2, 0)
                birth, extra = wall.birth(address)
                self.assertEqual(extra, 0)
                top = check_chain(self, 38, address)
                self.assertEqual((top.outside, top.duration, top.end[-1]), (4, 4, 1))
                groups[len(address), sum(address), birth] += 1
        self.assertEqual(groups[11, 16, 24], 12)

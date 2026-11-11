import unittest
from collections import Counter
from math import comb

from binary_mass_retiming import retiming_word_fast
from four_cell_dynamics import (FourCellOrbit, advance, orbit_shift,
                                period_census, section_at, section_prefix,
                                section_return)
from mass_shell_reflections import reversible_cycle_count
from snaperz import sweep
from test_rotation_chamber import compositions


class FourCellTests(unittest.TestCase):
    def test_all_small_cycles_addresses_and_census(self):
        for width in range(1,5):
            for mass in range(21):
                unseen = set(compositions(width, mass))
                counts, keys, preserved = Counter(), set(), 0
                while unseen:
                    start = x = min(unseen)
                    states = []
                    while not states or x != start:
                        states.append(x)
                        unseen.remove(x)
                        x = sweep(x)
                    orbit = FourCellOrbit(start)
                    self.assertEqual(orbit.period, len(states))
                    self.assertNotIn(orbit.key, keys)
                    keys.add(orbit.key)
                    counts[len(states)] += 1
                    preserved += retiming_word_fast(start) in states
                    for t,y in enumerate(states):
                        self.assertEqual(orbit.state_at(orbit.phase+t), y)
                        located = FourCellOrbit(y)
                        self.assertEqual(located.key, orbit.key)
                        self.assertEqual(located.phase, (orbit.phase+t) % orbit.period)
                    self.assertEqual(orbit.terminal_visits(orbit.phase, orbit.period),
                                     sum(y[-1] == 1 for y in states))
                self.assertEqual(period_census(width, mass), dict(counts))
                self.assertEqual(sum(p*c for p,c in counts.items()), comb(mass+width-1,width-1))
                self.assertEqual(preserved, reversible_cycle_count(width,mass))

    def test_partial_powers_and_membership(self):
        for x in compositions(4,9):
            orbit = FourCellOrbit(x)
            y, visits = x, 0
            for t in range(2*orbit.period+3):
                result = advance(x,t)
                self.assertEqual((result['endpoint'],result['terminal_visits']), (y,visits))
                self.assertEqual(orbit_shift(x,y), t % orbit.period)
                visits += y[-1] == 1
                y = sweep(y)
        self.assertIsNone(orbit_shift((1,4,3,0),(1,4,2,1)))

    def test_general_section_observable(self):
        for r in range(1,7):
            for mass in range(9):
                for z in compositions(r,mass):
                    work, x, count = Counter(), (1,)+z, 0
                    successor, duration = section_return(z,work)
                    for t in range(duration):
                        self.assertEqual(section_at(z,t,work),x)
                        self.assertEqual(section_prefix(z,t,work),count)
                        count += x[-1] == 1
                        x = sweep(x)
                    self.assertEqual(x,(1,)+successor)
                    self.assertEqual(section_prefix(z,duration,work),count)

    def test_binary_mass_and_time(self):
        big, horizon = 10**200, 10**1000
        for x in ((big,0,0,0),(1,0,big,7),(1,big,1,2),
                  (1,1,big,3),(0,big,5,1),(1,0,0,big),(0,0,0,big)):
            work = Counter()
            result = advance(x,horizon,work)
            orbit = FourCellOrbit(x,work)
            self.assertEqual(sweep(result['endpoint']), orbit.state_at(orbit.phase+horizon+1))
            self.assertEqual(orbit_shift(x,result['endpoint'],work), horizon % orbit.period)
            self.assertLessEqual(work['section_returns'],16)
            self.assertLess(work['local_gates'],1000)
        for mass in (big,big+1,big+2):
            counts = period_census(4,mass)
            self.assertEqual(sum(p*c for p,c in counts.items()),comb(mass+3,3))
            expected = 3*(mass//2)+5+((mass-3)*(mass-4)//2+2*int((mass-5)%3==0))//3
            self.assertEqual(sum(counts.values()),expected)

    def test_empty_and_validation(self):
        self.assertEqual(advance((),10),dict(endpoint=(),elapsed=10,terminal_visits=0,period=1))
        self.assertEqual(period_census(0,0),{1:1})
        self.assertEqual(period_census(0,1),{})
        for x in ((1,)*5,(-1,), (True,), (1.0,)):
            with self.assertRaises(ValueError):
                FourCellOrbit(x)
        for args in ((5,1),(4,-1),(True,1)):
            with self.assertRaises(ValueError):
                period_census(*args)
        with self.assertRaises(ValueError):
            advance((1,),-1)


if __name__ == '__main__':
    unittest.main()

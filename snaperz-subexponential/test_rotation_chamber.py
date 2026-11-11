import unittest
from collections import Counter
from math import comb
from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import retiming_word_fast
from rotation_chamber import (RotationChamber, advance, chamber_census,
                              orbit_shift)
from snaperz import sweep


def compositions(width, mass):
    if width == 1:
        yield (mass,)
    else:
        for head in range(mass+1):
            for tail in compositions(width-1, mass-head):
                yield (head,)+tail


def section(word):
    r = len(word)
    return (1,)+tuple(a+r-1 for a in word[:-1])+(word[-1],)


def literal_orbit(x):
    states, y = [], x
    while not states or y != x:
        states.append(y)
        y = sweep(y)
    return states


class RotationChamberTests(unittest.TestCase):
    def test_return_rotation_and_reflection(self):
        for r in range(1,10):
            for a in range(20):
                u = tuple((a+3*i*i+i) % 7 for i in range(r))
                x = section(u)
                y = x
                for t in range(1, r+u[0]+1):
                    y = sweep(y)
                    if t < r+u[0]:
                        self.assertNotEqual(y[0], 1)
                self.assertEqual(y, section(u[1:]+u[:1]))
                self.assertEqual((1,)+retiming_word_fast(x[1:]), section(u[::-1]))

    def test_exhaustive_necklaces_and_physical_cycles(self):
        for r in range(1,7):
            for surplus in range(6):
                seen, lengths, reversible = set(), Counter(), 0
                for u in compositions(r, surplus):
                    x = section(u)
                    if x in seen:
                        continue
                    states = literal_orbit(x)
                    seen.update(states)
                    lengths[len(states)] += 1
                    reversible += retiming_word_fast(x) in states
                    orbit, phase = RotationChamber.locate(x)
                    self.assertEqual(orbit.period, len(states))
                    for t, y in enumerate(states):
                        self.assertEqual(orbit.state_at(phase+t), y)
                        found, index = RotationChamber.locate(y)
                        self.assertEqual(found.word, orbit.word)
                        self.assertEqual(index, (phase+t) % orbit.period)
                    visits = sum(y[-1] == 1 for y in states)
                    self.assertEqual(orbit.terminal_visits_per_period, visits)
                mass = surplus+1+(r-1)**2
                result = chamber_census(r+1, mass)
                self.assertEqual(result['states'], len(seen))
                self.assertEqual(result['cycles'], sum(lengths.values()))
                self.assertEqual(result['period_counts'], dict(lengths))
                self.assertEqual(result['reversible_cycles'], reversible)

    def test_partial_terminal_counts(self):
        for r in range(1,7):
            for last in range(4):
                u = tuple(i % 3 for i in range(r-1))+(last,)
                states = literal_orbit(section(u))
                orbit, phase = RotationChamber.locate(states[0])
                for start in range(len(states)):
                    for duration in (0, 1, 2, r, r+2, len(states)-1, 3*len(states)+7):
                        expected = sum(states[(start+t) % len(states)][-1] == 1
                                       for t in range(duration))
                        self.assertEqual(orbit.terminal_visits(phase+start, duration), expected)
                        result = advance(states[start], duration)
                        self.assertEqual(result['endpoint'], states[(start+duration) % len(states)])
                        self.assertEqual(result['terminal_visits'], expected)

    def test_membership_on_complete_mass_shells(self):
        for width in range(2,6):
            for mass in range(1,11):
                r, expected = width-1, set()
                surplus = mass-1-(r-1)**2
                if surplus >= 0:
                    for u in compositions(r, surplus):
                        expected.update(literal_orbit(section(u)))
                accepted = set()
                for x in compositions(width, mass):
                    try:
                        orbit, phase = RotationChamber.locate(x)
                    except ValueError:
                        continue
                    accepted.add(x)
                    self.assertEqual(orbit.state_at(phase), x)
                self.assertEqual(accepted, expected)

    def test_membership_clock_and_exchanged_pair(self):
        x, y = section((2,1,0)), section((2,0,1))
        self.assertIsNone(orbit_shift(x, y))
        self.assertEqual(orbit_shift(x, sweep(x)), 1)
        self.assertIsNotNone(orbit_shift(retiming_word_fast(x), y))
        for t, z in enumerate(literal_orbit(x)):
            self.assertEqual(orbit_shift(x, z), t)

    def test_huge_binary_mass_and_time(self):
        work = Counter()
        u = tuple((1 << 1000)+i*i for i in range(32))
        orbit = RotationChamber(u, work)
        self.assertEqual(orbit.period, sum(u)+32*32)
        for t in (0, 1, 31, 32, 33, (1 << 1000)-1, 10**1000, -(10**1000)):
            x = orbit.state_at(t)
            self.assertEqual(sweep(x), orbit.state_at(t+1))
            self.assertEqual(inverse_sweep(x), orbit.state_at(t-1))
            other, phase = RotationChamber.locate(x, work)
            self.assertEqual(other.word, orbit.word)
            self.assertEqual(phase, t % orbit.period)
        x, t = orbit.state_at(10**1000), 1000
        y, visits = x, 0
        for _ in range(t):
            visits += y[-1] == 1
            y = sweep(y)
        result = advance(x, t, work)
        self.assertEqual((result['endpoint'], result['terminal_visits']), (y, visits))
        self.assertLess(work['local_gates'], 100000)
        census = chamber_census(33, orbit.mass)
        self.assertEqual(sum(p*c for p,c in census['period_counts'].items()), census['states'])

    def test_validation(self):
        for word in ((), (True,), (-1,), (1.0,)):
            with self.assertRaises(ValueError):
                RotationChamber(word)
        for state in ((1,), (0,2), (2,0,0,0), (1,0,0)):
            with self.assertRaises(ValueError):
                RotationChamber.locate(state)
        for args in ((1,0), (2,-1), (True,2), (3,1.0)):
            with self.assertRaises(ValueError):
                chamber_census(*args)
        self.assertEqual(chamber_census(4, 0)['cycles'], 0)
        with self.assertRaises(ValueError):
            advance((1,2), -1)

    def test_uniform_density_bound(self):
        for r in range(2,17):
            c = 1+(r-1)**2
            for surplus in tuple(range(51))+(10**100,):
                mass = c+surplus
                result = chamber_census(r+1, mass)
                total = comb(mass+r, r)
                period = mass+2*r-2
                good = period*result['period_counts'].get(period, 0)
                left = (total-good)*(mass+1)*(surplus+r-1)
                right = total*((r-1)*c*(surplus+r-1)+(r-1)**2*(mass+1))
                self.assertLessEqual(left, right)


if __name__ == '__main__':
    unittest.main()

import unittest
from collections import Counter

from quadratic_five_cell import (QuadraticFiveOrbit, advance, macro_summary,
                                 orbit_shift)
from snaperz import sweep
from test_rotation_chamber import compositions


def is_section(x):
    return x[0] == x[1] == x[3] == 1 and x[2] >= 2


def literal_orbit(x):
    states,y = [],x
    while not states or y != x:
        states.append(y)
        y = sweep(y)
    return states


class QuadraticFiveTests(unittest.TestCase):
    def test_every_macro_branch_and_observable(self):
        for a in range(2,41):
            for b in range(41):
                x=(1,1,a,1,b)
                duration=visits=returns=0
                while True:
                    visits += x[-1] == 1
                    x=sweep(x)
                    duration += 1
                    returns += x[0] == 1
                    if is_section(x):
                        break
                expected=macro_summary(a,b)
                self.assertEqual((x,duration,returns,visits),
                                 (expected['endpoint'],expected['elapsed'],
                                  expected['head_one_returns'],expected['terminal_visits']))

    def test_complete_cycles_and_all_phase_addresses(self):
        for mass in range(5,31):
            total=0
            for a in ((2,) if mass % 2 else (2,3)):
                b=mass-3-a
                orbit=QuadraticFiveOrbit(a,b)
                states=literal_orbit((1,1,a,1,b))
                total += len(states)
                expected=(mass*mass+mass-19 if mass % 2 else
                          (mass*mass+2*mass-14)//2 if a==2 else (mass*mass-24)//2)
                self.assertEqual(orbit.period,expected)
                self.assertEqual(len(states),expected)
                self.assertEqual(orbit.visits_per_period,sum(x[-1]==1 for x in states))
                for t,x in enumerate(states):
                    self.assertEqual(orbit.state_at(t),x)
                    found=QuadraticFiveOrbit.locate(x)
                    self.assertEqual((found.key,found.phase),(orbit.key,t))
            self.assertEqual(total,mass*mass+mass-19)

    def test_macro_clock_prefixes_and_partial_counts(self):
        for mass in range(5,41):
            for a in ((2,) if mass%2 else (2,3)):
                orbit=QuadraticFiveOrbit(a,mass-3-a)
                elapsed=visits=0
                for j in range(2*orbit.length+1):
                    self.assertEqual((orbit.clock(j),orbit.count_to_macro(j)),(elapsed,visits))
                    aa,bb=orbit.macro_parameters(j)
                    summary=macro_summary(aa,bb)
                    elapsed+=summary['elapsed']
                    visits+=summary['terminal_visits']
                states=literal_orbit((1,1,a,1,mass-3-a))
                for start in (0,1,len(states)//2,len(states)-1):
                    for length in (0,1,4,mass,2*len(states)+7):
                        expected=sum(states[(start+t)%len(states)][-1]==1 for t in range(length))
                        self.assertEqual(orbit.terminal_visits(start,length),expected)
                        result=advance(states[start],length)
                        self.assertEqual((result['endpoint'],result['terminal_visits']),
                                         (states[(start+length)%len(states)],expected))

    def test_exact_membership_on_full_mass_shells(self):
        for mass in range(5,13):
            expected=set()
            for a in ((2,) if mass%2 else (2,3)):
                expected.update(literal_orbit((1,1,a,1,mass-3-a)))
            accepted=set()
            for x in compositions(5,mass):
                try:
                    orbit=QuadraticFiveOrbit.locate(x)
                except ValueError:
                    continue
                accepted.add(x)
                self.assertEqual(orbit.state_at(orbit.phase),x)
            self.assertEqual(accepted,expected)
        self.assertIsNone(orbit_shift((1,1,2,1,1),(1,1,3,1,0)))

    def test_binary_mass_quadratic_clock(self):
        big=10**200
        for a,b in ((2,big),(2,big+1),(3,big)):
            work=Counter()
            orbit=QuadraticFiveOrbit(a,b,work)
            t=10**1000
            x=orbit.state_at(t)
            self.assertEqual(sweep(x),orbit.state_at(t+1))
            found=QuadraticFiveOrbit.locate(x,work)
            self.assertEqual((found.key,found.phase),(orbit.key,t%orbit.period))
            y,visits=x,0
            for _ in range(1000):
                visits+=y[-1]==1
                y=sweep(y)
            result=advance(x,1000,work)
            self.assertEqual((result['endpoint'],result['terminal_visits']),(y,visits))
            self.assertLess(work['section_returns'],100)
            self.assertLess(work['local_gates'],5000)
            self.assertGreater(orbit.length,big//3)

    def test_validation(self):
        for a,b in ((1,0),(2,-1),(True,2),(2,1.0)):
            with self.assertRaises(ValueError):
                QuadraticFiveOrbit(a,b)
        for x in ((5,0,0,0,0),(0,1,2,1,1),(1,1,1,1),(-1,1,2,1,2)):
            with self.assertRaises(ValueError):
                QuadraticFiveOrbit.locate(x)
        with self.assertRaises(ValueError):
            advance((1,1,2,1,0),-1)


if __name__ == '__main__':
    unittest.main()

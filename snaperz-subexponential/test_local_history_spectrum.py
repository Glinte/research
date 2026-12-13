import unittest
from math import gcd, lcm, prod

from frontier_six import compile_six, instructions
from local_history_seams import PRICE, size
from local_history_spectrum import (build, certificate, clock, erodible, erodible_tables,
                                    erodible_width, for_width, port, prime_powers, tape)
from period_spectrum import counter, data
from snaperz import sweep


class ActiveSpectrum(unittest.TestCase):
    def test_instruction_certificate(self):
        self.assertTrue(certificate())
        self.assertEqual([size(port(j, h, 0)) for h in range(2) for j in range(2)],
                         [(3657287, 8), (15385232, 9), (3284982738, 11),
                          (3282691607, 11)])

    def test_clock(self):
        for b in (2, 3, 5, 8, 33):
            c = clock(b)
            runs = list(instructions(counter(b)))
            for lane in range(2):
                counts = [(p.nonlinear, m) for p, m in runs if p.lane == lane]
                self.assertEqual(sum(m for _, m in counts), c.passes-1)
                self.assertEqual(sum(m for h, m in counts if h), (1 if lane else 12)*(26*b-8))
            self.assertEqual(c.letters, 1203098230626*b-381268254396)
            self.assertEqual(c.mass, 85240*b-36119)
            self.assertEqual(c.width, 653282339315158*b-207028662173680)
            self.assertEqual(c.offset, 542*(c.letters-1)+2)
            self.assertLess(c.offset+11+111*14+47, c.turn)
            self.assertEqual(c.passes % 6, 0)
        c = clock(2)
        for q in range(1, 5):
            length, mass = zip(*(size(w) for w in tape(2, q, q-1)))
            self.assertEqual((sum(length), sum(mass)), (c.letters, c.mass))
            self.assertEqual(PRICE*sum(length)+sum(mass), c.turn)

    def test_marker_schedule(self):
        # A is supported on 0..3, B on 0,1,5 modulo 10 in the wire blocks.
        for b in (2, 3, 5, 8):
            c = clock(b)
            possible = set(range(4)) | {j for j in range(60*b) if j % 10 in (0, 1, 5)}
            for j in possible:
                self.assertFalse(all((j+t) % c.passes in possible for t in range(5)))
        program = compile_six(counter(2))
        for q in range(1, 5):
            state = program.configuration(data(2, q))
            self.assertEqual(state[:2], (1, 1))
            self.assertEqual(program.turn(state)[:2], (0, 0))

    def test_moduli(self):
        for b in range(2, 11):
            limit = 1 << b
            powers = list(prime_powers(b, (limit-1)//b))
            self.assertEqual(len(powers), (limit-1)//b)
            self.assertEqual(lcm(*powers), prod(powers))
            self.assertTrue(all(q*q > limit >= q for q in powers))
            orbit = build(b, len(powers))
            self.assertEqual(orbit.moduli[::2], tuple(powers))
            self.assertEqual(orbit.moduli[1::2], (1,)*(len(powers)-1))
            self.assertEqual(orbit.period, lcm(*(orbit.clock.application*q for q in powers)))
            self.assertEqual(orbit.width, (2*len(powers)-1)*orbit.clock.width)
            self.assertEqual(orbit.period, 6*orbit.clock.turn*orbit.min_endpoints)

    def test_padding(self):
        for n in (10**17, 10**18, 2**64, 2**64+1):
            orbit = for_width(n)
            k = orbit.clock.application
            self.assertEqual(orbit.width, n)
            self.assertTrue(4 <= orbit.padding < 4+2*orbit.clock.width)
            self.assertEqual(k % 3, 0)
            self.assertGreaterEqual(orbit.period, orbit.min_endpoints)
            self.assertLessEqual(orbit.site_period_bound, k*2*n)
            for x, y in zip(orbit.moduli, orbit.moduli[1:]):
                self.assertEqual(gcd(x, y), 1)
                self.assertLessEqual(lcm(k*x, k*y), orbit.site_period_bound)
        self.assertEqual(for_width(2**64).min_endpoints.bit_length(), 13321)

    def test_erodible_split(self):
        x = (2, 0, 6, 1, 0, 0, 1, 2, 0, 0, 0, 0, 1, 1, 2, 0, 1, 1, 1)
        self.assertEqual(sum(x), len(x))
        self.assertTrue(all(sum(x[:i]) >= i for i in range(len(x))))
        y = x
        for _ in range(84):
            self.assertTrue(y)
            y = sweep(y)
            if y[-1]:
                y = y[:-1]
        self.assertFalse(y)
        orbit = [x]
        for _ in range(437):
            orbit.append(sweep(orbit[-1]))
        self.assertEqual(sweep(orbit[-1]), x)
        self.assertEqual(len(set(orbit)), 438)
        divisors = [d for d in range(1, 439) if 438 % d == 0]
        periods = [next(d for d in divisors if w == w[:d]*(438//d)) for w in zip(*orbit)]
        self.assertEqual(periods, [146]*11+[73]+[219]*7)
        self.assertEqual(sum(a[-1] for a in orbit), 16)
        self.assertEqual([sum(a[:12])-12 for a in orbit], ([0]*56+[2, 2, 2, 1]+[0]*13)*6)
        self.assertEqual(orbit[55], erodible(()))

    def test_erodible_tables(self):
        base, tables = erodible_tables()
        self.assertEqual(len(base), 438)
        self.assertNotEqual(tables[51][0][:23], tables[71][0][:23])
        for blocks in ((51,), (71,), (51, 71), (71, 51), (71, 51, 51, 71)):
            x = erodible(blocks)
            for t in range(1, 439):
                x = sweep(x)
                self.assertEqual(x, erodible(blocks, t))
        for n in range(3519, 3519+51):
            x = erodible_width(n)
            self.assertEqual(len(x), n)
            self.assertEqual(sum(x), n)

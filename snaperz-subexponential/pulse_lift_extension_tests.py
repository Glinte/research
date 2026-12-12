import itertools
import unittest

import fuss_sweep
import pulse_lift_extension as ext


def profiles():
    for m in range(4):
        yield from itertools.product((1, 2, 3), repeat=m)


def direct(x, k, ell):
    y = x+(x[-1],)
    t = v = 0
    while True:
        t += 1
        y = ext.sweep(y, k+(ell,))
        v += y[-1] == sum(k)+ell
        if y[-1] == y[-2]:
            return ext.Visit(y[:-1], t, v)


def direct_lap(k):
    root = x = (0,)*(len(k)+1)
    t = v = 0
    while True:
        t += 1
        x = ext.sweep(x, k)
        v += x[-1] == sum(k)
        if x == root:
            return t, v


def induced(x, k):
    for h in range(1, sum(k)+1):
        if x[-1] >= h:
            x = ext.sweep(x, k)
            while x[-1] < h:
                x = ext.sweep(x, k)
    return x


class ExtensionTests(unittest.TestCase):
    def test_inverse(self):
        for k in profiles():
            for x in ext.words(k):
                for b in range(x[-1], sum(k)+1):
                    self.assertEqual(ext.inverse(ext.sweep(x, k, b), k, b), x)

    def test_crossings(self):
        for k in profiles():
            seen = set()
            for x in ext.words(k):
                if x in seen:
                    continue
                z, items = x, []
                while z not in seen:
                    seen.add(z)
                    items.append(z)
                    z = ext.sweep(z, k)
                p = [y[-1] for y in items]
                base = 10**80
                slots = ext.crossings(p)
                large = ext.crossings([a+base for a in p])
                for i, y in enumerate(items):
                    z, d, u = ext.crossing(y, k)
                    self.assertEqual(slots[i], (d, u))
                    self.assertEqual(large[(i-base) % len(p)], (d+base, u+base))
                    self.assertEqual(z, induced(y, k))

    def test_all_ties(self):
        for k in profiles():
            section = ext.Section(k)
            for x in ext.words(k):
                for ell in (1, 2, 3, 5):
                    expected = direct(x, k, ell)
                    self.assertEqual(ext.tie_return(x, k, ell), expected)
                    self.assertEqual(section.visit(x, ell)[0], expected)
            self.assertEqual(len(section.index), len(list(ext.words(k))))

    def test_laps(self):
        for k in profiles():
            section = ext.Section(k)
            for ell in (1, 2, 5):
                lap = section.lap(ell)
                self.assertEqual((lap.period(ell), lap.terminals),
                                 direct_lap(k+(ell,)))
                other = ell+lap.modulus*10**50
                self.assertEqual(section.lap(other), lap)
                self.assertEqual(lap.period(other)-lap.period(ell),
                                 lap.slope*(other-ell))

    def test_single_class(self):
        for k in profiles():
            section = ext.Section(k)
            one = ext.single_class(k)
            self.assertEqual(one, section.lap(one.residue or one.modulus))
            for ell in range(1, one.modulus+1):
                y = section.visit((0,)*(len(k)+1), ell)[0].endpoint
                self.assertEqual(y[-1] == 0, ell % one.modulus == one.residue)

    def test_unit_chain(self):
        k, periods = ext.unit_chain(19)
        for j, r in enumerate(k):
            self.assertEqual(ext.single_class(k[:j]).period(r), periods[j+1])
            self.assertEqual(direct_lap(k[:j+1])[0], periods[j+1])

    def test_single_uniform(self):
        for r, stop in ((1, 21), (2, 15), (3, 7), (4, 6), (5, 6)):
            for m in range(1, stop):
                one = ext.single_class((r,)*(m-1))
                self.assertEqual(ext.homogeneous_single(m, r),
                                 r % one.modulus == one.residue)

    def test_huge(self):
        section = ext.Section((1, 2, 3, 1))
        ell = 10**100+7
        for x in ext.words(section.k):
            self.assertEqual(section.visit(x, ell)[0],
                             ext.tie_return(x, section.k, ell))

    def test_physical(self):
        for n in range(1, 25):
            expected = fuss_sweep.count(n, paired=False)
            self.assertEqual(ext.count(n), expected)
            if n % 2 == 0:
                self.assertEqual(ext.count(n, paired=True), expected)


if __name__ == '__main__':
    unittest.main()

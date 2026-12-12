import itertools
import unittest

from coincidence import extend, physical, rebuild
from controlled_peak import positions
from fuss_sweep import sweep, words
from orbit_lift_diagonal import decode
from snaperz import sweep as scalar


def cycles(m, k):
    seen = set()
    for first in words(m, k):
        if first in seen:
            continue
        states = []
        w = first
        while True:
            states.append(w)
            seen.add(w)
            w = sweep(w, k)
            if w == first:
                break
        yield tuple(states)


class Tests(unittest.TestCase):
    def test_all_cycles(self):
        for k, last in ((1, 10), (2, 8), (3, 6), (4, 6)):
            for m in range(1, last+1):
                for states in cycles(m, k):
                    q = len(states)
                    if k <= 2:
                        v = decode(states[0], k)
                        for row in physical(states, k):
                            self.assertEqual(row, positions(v)[k-1::k])
                            v = scalar(v)
                    cols = list(zip(*states))
                    markers = []
                    for x, z in itertools.pairwise(cols):
                        ties = tuple(a == b for a, b in zip(x, z))
                        markers.append(ties)
                        if not any(ties):
                            self.assertEqual(min(z), max(z))
                            self.assertGreater(min(z), max(x)+k)
                            continue
                        lift = extend(x, ties, k)
                        self.assertEqual(lift.column, z)
                        if k == 1:
                            for t in range(q):
                                self.assertEqual(z[t] > z[t-1], ties[t-1] and not ties[t])
                    if all(max(c) == i*k for i, c in enumerate(cols)):
                        self.assertEqual(rebuild(markers, k, q), states)

    def test_no_spurious_markers(self):
        for k, m in ((1, 3), (2, 3), (3, 2)):
            for q in range(1, 8):
                genuine = {v for c in cycles(m, k) if q % len(c) == 0
                           and all(max(x) == i*k for i, x in enumerate(zip(*c))) for v in c}
                found = []
                for markers in itertools.product(list(itertools.product((0, 1), repeat=q)),
                                                 repeat=m-1):
                    try:
                        c = rebuild(markers, k, q)
                    except ValueError:
                        continue
                    self.assertEqual(tuple(sweep(w, k) for w in c), c[1:]+c[:1])
                    found.append(c[0])
                self.assertCountEqual(found, genuine)


if __name__ == "__main__":
    unittest.main()

import unittest
from itertools import product

from frontier_pulse import BASE, CONTROL, STATES, bound, diagonal, switch
from snaperz import states
from two_cut import right_step


class PulseTest(unittest.TestCase):
    def test_exact_switch(self):
        for s in range(2):
            for pulse in range(2):
                new, out = switch(s, pulse)
                self.assertEqual(new, s ^ pulse)
                self.assertEqual(len(out), 105 if pulse else 50)

    def test_repeated_inputs(self):
        for r in range(5):
            w = CONTROL+BASE*r
            y = STATES[0]
            z = []
            for t, bit in enumerate(2*w, 1):
                y = right_step(y, bit)
                z.append(y[-1])
                if t == len(w):
                    self.assertEqual(y, STATES[1])
            self.assertEqual(y, STATES[0])
            self.assertEqual(bytes(w+w).index(bytes(w), 1), len(w))
            self.assertEqual(z.count(0), 30*(2+r))
            self.assertEqual(sum((z*2)[i:i+45] == [1]*45 for i in range(len(z))), 1)

    def test_feedback_cycles(self):
        for k in range(1, 6):
            for h in range(-k-2, 3):
                n = max(0, h, -k-h)
                graph = {
                    (y, m): diagonal(y, h, m)
                    for y in states(k+1) for m in product(range(2), repeat=n)
                }
                self.assertEqual(len(graph), bound(k, h))
                done = set()
                for start in graph:
                    v = start
                    here = {}
                    while v is not None and v not in done:
                        here[v] = len(here)
                        done.add(v)
                        v = graph[v]
                    if v not in here:
                        continue
                    cycle = list(here)[here[v]:]
                    if h > -k:
                        cycle.reverse()
                    for i, (y, _) in enumerate(cycle):
                        bit = cycle[(i+h) % len(cycle)][0][-1]
                        self.assertEqual(right_step(cycle[i-1][0], bit), y)


if __name__ == "__main__":
    unittest.main()

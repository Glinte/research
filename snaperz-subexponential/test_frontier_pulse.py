import unittest
from itertools import product

from frontier_pulse import BASE, CONTROL, STATES, bound, diagonal, switch
from frontier_counter import catalan
from snaperz import states
from two_cut import right_step


class PulseTest(unittest.TestCase):
    def test_exact_switch(self):
        for s in range(2):
            for pulse in range(2):
                new, out = switch(s, pulse)
                self.assertEqual(new, s ^ pulse)
                self.assertEqual(len(out), 155 if pulse else 50)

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
            self.assertEqual(z.count(0), 90+30*r)
            self.assertEqual(bytes(z*2).index(bytes(z), 1), len(z))

    def test_local_windows(self):
        witnesses = (
            "40002030101302400011012012001",
            "71110000060000002031110301100",
            "20202110120141000210201401001",
            "11140102001205011110002020111",
            "11130110310011201400200320001",
            "40004111002114110010020021101",
            "14001021112401013000020013010",
            "11121021102702000001020012011",
            "31203000103010211020320112000",
            "20210130020151000220011032000",
        )
        windows = set()
        for row in witnesses:
            y = tuple(map(int, row))
            self.assertTrue(catalan(y))
            self.assertEqual(len(y), 29)
            w = []
            for _ in range(189):
                w.append(y[-1])
                y = right_step(y, 1)
            windows.update(tuple(w[i:i+29]) for i in range(len(w)-28))
        for a, b in product((BASE, CONTROL), repeat=2):
            self.assertTrue(all((a+b)[i:i+29] in windows for i in range(len(a))))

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

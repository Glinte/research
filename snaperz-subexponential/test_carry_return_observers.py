"""Cross-check independent remote-bit observations of a gate circuit."""

import unittest

from carry_return_observers import Gate, Key, Observers, Weighted
from snaperz import reference_count


def read_literally(counter, tape, state, ticks):
    bits = list(tape)
    frames = []
    for _ in range(ticks):
        frame = set()
        for j, (sites, rule) in enumerate(counter.gates):
            inputs = tuple(bits[i] for i in sites)
            frame.update(Key(j, i, state, inputs, bit) for i, bit in enumerate(bits))
            output = rule(inputs)
            for i, value in zip(sites, output):
                bits[i] = value
            state = counter.update(state, j, inputs, output)
        frames.append(frame)
    return frames, (tuple(bits), state)


class ObserverTests(unittest.TestCase):
    def test_packed(self):
        for n in range(1, 7):
            for weights, modulus in ((range(2*n), 3), ([0]*n+[1]*n, None)):
                table = Weighted(weights, modulus)
                self.assertEqual(table.packed(), reference_count(n))
                ticks = table.work.copied+table.work.literals
                for t in range(ticks):
                    keys = {k for k, h in table.histories.items() if table.words.at(h.data, t)}
                    for j in range(len(table.gates)):
                        track = sorted(k for k in keys if k.j == j)
                        mass = sum(a*k.bit for a, k in zip(weights, track))
                        self.assertEqual({k.state for k in track}, {table.reduce(mass)})

    def test_arbitrary_gates(self):
        # The second rule erases its second input. No gate inverse is required.
        gates = (Gate((4, 1, 0), lambda u: (u[0], u[2], u[1] ^ u[0])),
                 Gate((2, 4), lambda u: (u[0], u[0])),
                 Gate((0, 3), lambda u: (u[1], 1-u[0])))
        table = Observers(gates, lambda s, j, u, v: (s+j+sum(u)) % 5)
        tape = (0, 0, 1, 1, 0)
        frames, end = read_literally(table, tape, 4, 171)
        self.assertEqual(table.trace(tape, len(frames), 4), end)
        self.assertGreater(table.work.copied, 0)
        for t, frame in enumerate(frames):
            self.assertEqual(frame, {k for k, h in table.histories.items()
                                     if table.words.at(h.data, t)})
        offers = {k: h.data for k, h in table.histories.items()}
        for equations, _ in table.verify.equations(offers, len(frames)):
            self.assertLessEqual(max(map(len, equations.values()), default=0), 16)

    def test_first_errors(self):
        counter = Weighted([2, 3, 5, 7, 11, 13], 7)
        tape = (1, 1, 1, 0, 0, 0)
        first = counter.start(tape, 3)
        frames, end = read_literally(counter, *first, 23)
        w, verify = counter.words, counter.verify

        def encode(data):
            return {k: w.build(int(k in f) for f in data) for k in set.union(*data)}

        original = encode(frames)
        self.assertEqual(verify.agree(frames[0], original, 23), 23)
        self.assertEqual(verify.after(original, 22), end)
        for t in (0, 1, 9, 22):
            for j in (0, 2, 3):
                # Replacing a complete set of same-gate records keeps every
                # same-gate marginal equal. The adjacent gate must catch it.
                bad = frames.copy()
                bad[t] = {k._replace(state=17) if k.j == j else k for k in bad[t]}
                self.assertEqual(verify.agree(frames[0], encode(bad), 23), t)
                bad[t] = {k for k in frames[t] if k.i != 5 or k.j != j}
                self.assertEqual(verify.agree(frames[0], encode(bad), 23), t)


if __name__ == '__main__':
    unittest.main()

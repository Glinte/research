import unittest

from frontier_space import Schedule


class SpaceTests(unittest.TestCase):
    def test_schedule(self):
        for m, k in ((1, 1), (2, 1), (2, 2), (3, 3), (4, 3)):
            schedule = Schedule(m, k)

            def successor(logic, word):
                # Rotate, then XOR a low bit. All four states are reachable
                # at m=2 and the readout depends on the initial configuration.
                return (logic.flip(word[-1]),)+word[:-1]

            circuit = schedule.compile(successor)
            for x in range(min(2**m, 4)):
                expected = x
                for _ in range(2**m):
                    expected = ((expected*2) % (2**m)) + 1-(expected >> (m-1))
                state = start = schedule.start(circuit, x)
                period = schedule.base+(expected % (2**k))
                for t in range(period):
                    if t:
                        self.assertNotEqual(state, start)
                    if t == schedule.hold:
                        readout = sum(bit << i for i, bit in enumerate(state[m:2*m]))
                        self.assertEqual(readout, expected)
                    state = circuit.apply(state)
                    self.assertFalse(any(state[schedule.state_bits:]))
                self.assertEqual(state, start)

    def test_noninjective(self):
        schedule = Schedule(3, 3)

        def successor(logic, word):
            return logic.choose(logic.all_of(word), word, logic.add_constant(word, 1))

        circuit = schedule.compile(successor)
        state = start = schedule.start(circuit)
        for t in range(schedule.base+7):
            if t:
                self.assertNotEqual(state, start)
            state = circuit.apply(state)
        self.assertEqual(state, start)

    def test_validation(self):
        for m, k in ((1, 0), (3, 4), (0, 0), (3, -1)):
            with self.assertRaises(ValueError):
                Schedule(m, k)

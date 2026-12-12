from itertools import product
import unittest

from frontier_rotor import Machine


def reference(rotor, tape, state, head, port, delay):
    """Literal port pairing, including missing incoming edges."""
    machine = rotor.machine
    if state == machine.halt and head == 0 and not port:
        readout = sum((x & mask) << i for i, (x, mask) in enumerate(zip(tape, rotor.mask)))
        limit = rotor.scale*readout
        if delay <= limit:
            delay = (delay+1) % (limit+1)
    if port:
        q, x = divmod(port-1, 2)
        new, y, step = machine.rules[q][x]
        i = head-step
        if state == new and 0 <= i < len(tape) and tape[i] == y:
            tape = tape[:i]+(x,)+tape[i+1:]
            state, head, port = q, i, 0
    elif state < machine.halt:
        q, x = state, tape[head]
        new, y, step = machine.rules[q][x]
        if 0 <= head+step < len(tape):
            tape = tape[:head]+(y,)+tape[head+1:]
            state, head, port = new, head+step, 1+2*q+x
    if head or not delay:
        port = (port+1) % machine.degree
    return rotor.state(tape, state, head, port, delay)


class RotorTests(unittest.TestCase):
    def test_pairing(self):
        machine = Machine((((0, 1, 1), (1, 0, -1)),))
        rotor = machine.compile(3, (1, 0, 1))
        for args in product(product(range(2), repeat=3), range(2), range(3), range(3), (0, 1)):
            y = rotor.circuit.apply(rotor.state(*args))
            self.assertEqual(y, reference(rotor, *args))

    def test_stationary(self):
        machine = Machine((((1, 1, 0), (1, 1, 0)),))
        rotor = machine.compile(1)
        for args in product(((0,), (1,)), (1,), (0,), (0,), range(2*rotor.scale)):
            y = rotor.circuit.apply(rotor.state(*args))
            self.assertEqual(y, reference(rotor, *args))
        # The halt root has two predecessors and one extra delay.
        x = start = rotor.state((0,))
        for i in range(3*machine.degree+rotor.scale):
            if i:
                self.assertNotEqual(x, start)
            x = rotor.circuit.apply(x)
        self.assertEqual(x, start)

    def test_motion_and_halt(self):
        # The initial step goes right and writes 1. The next step
        # returns to the leftmost cell and halts.
        machine = Machine((((1, 1, 1), (1, 1, 1)), ((2, 0, -1), (2, 0, -1))))
        rotor = machine.compile(2, (0, 1))
        # At this root there are two predecessors at cell one and
        # each has two predecessors at cell zero.
        state = start = rotor.state((0, 0))
        for i in range(7*machine.degree):
            if i:
                self.assertNotEqual(state, start)
            state = rotor.circuit.apply(state)
        self.assertEqual(state, start)

    def test_linear_size(self):
        machine = Machine((((0, 1, 1), (1, 0, -1)),))
        measures = []
        for n in (3, 10, 30):
            c = machine.compile(n).circuit
            # This evaluates the final stream length without materializing
            # its very large explicit list of instruction references.
            previous = 0
            length = 8*c.wires+8
            for port, u, v in c.sites():
                length += 4+max(0, previous-v)
                previous = v
            measures.append(length/n)
        self.assertLess(max(measures), 2*min(measures))

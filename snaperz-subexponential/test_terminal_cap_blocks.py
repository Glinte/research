import unittest
from itertools import product
from math import factorial

from snaperz import sweep
from terminal_cap_blocks import (ConstructionBudgetExceeded, Evaluator,
                                 WordProgram, box_size, staircase)


def compositions(total, width):
    if width == 1:
        yield (total,)
    else:
        for first in range(total+1):
            for tail in compositions(total-first, width-1):
                yield (first,)+tail


def flux_step(state, incoming=0):
    """Independent update by conservation at successive cuts."""
    result = []
    for i, occupancy in enumerate(state[:-1]):
        effective = occupancy+incoming
        outgoing = 0 if effective == 0 else (-state[i+1] if effective == 1 else 1)
        result.append(effective-outgoing)
        incoming = outgoing
    return tuple(result)+(state[-1]+incoming,)


def literal_cycle(root, letters, cap):
    current, states, seen = root, [], set()
    while (current, len(states) % len(letters)) not in seen:
        if current[-1] > cap:
            return None
        phase = len(states) % len(letters)
        seen.add((current, phase))
        states.append(current)
        flux, required = letters[phase]
        if required is not None and current[0] != required:
            return None
        current = flux_step(current, flux)
    assert (current, len(states) % len(letters)) == (root, 0)
    return states


def program_for(letters):
    program, node = WordProgram(), 0
    for flux, required in letters:
        node = program.concat(node, program.letter(flux, required))
    return program, node


class TerminalCapTests(unittest.TestCase):
    def test_maximum_principle_over_all_small_masses(self):
        for width in range(1, 6):
            for mass in range(10):
                remaining = set(compositions(mass, width))
                while remaining:
                    root = current = next(iter(remaining))
                    orbit = []
                    while not orbit or current != root:
                        remaining.remove(current)
                        orbit.append(current)
                        updated = flux_step(current)
                        self.assertEqual(updated, sweep(current))
                        current = updated
                    maxima = tuple(map(max, zip(*orbit)))
                    self.assertTrue(all(a <= b+1 for a, b in zip(maxima, maxima[1:])))
                    self.assertLessEqual(mass, width*maxima[-1]+width*(width-1)//2)
                    if width >= 2:
                        self.assertLessEqual(mass, 1+(width-1)*maxima[-1]+(width-1)*(width-2)//2)

    def test_one_step_box_exit_is_terminal_violation(self):
        for width in range(1, 5):
            for cap in range(3):
                ceilings = staircase(width, cap)
                self.assertEqual(box_size(width, cap), factorial(cap+width)//factorial(cap))
                for state in product(*(range(a+1) for a in ceilings)):
                    for incoming in {0, 1, -state[0]}:
                        endpoint = flux_step(state, incoming)
                        self.assertTrue(all(a <= c for a, c in zip(endpoint[:-1], ceilings[:-1])))
                        program = WordProgram()
                        node = program.letter(incoming)
                        result = Evaluator(program, width, cap).summary(node, state)
                        self.assertEqual(result is None, endpoint[-1] > cap)

    def test_forced_recognizer_against_literal_trajectories(self):
        words = (((0, None),), ((0, 0),), ((1, None), (-1, 1)),
                 ((1, None), (0, None), (-1, 1)),
                 ((1, None), (1, None), (0, None), (-2, 2)))
        for word in words:
            program, node = program_for(word)
            for width in range(1, 4):
                for cap in range(3):
                    evaluator = Evaluator(program, width, cap)
                    for mass in range(6):
                        for root in compositions(mass, width):
                            reference = literal_cycle(root, word, cap)
                            actual = evaluator.recurrent(node, root)
                            self.assertEqual(actual is None, reference is None, (word, root, cap))
                            if actual is not None:
                                self.assertEqual(actual.joint_period, len(reference))
                                duration = 2*len(reference)+len(reference)//2
                                power = actual.advance(duration)
                                self.assertEqual(power['endpoint'], reference[duration % len(reference)])
                                count = 2*sum(x[-1] for x in reference)+sum(x[-1] for x in reference[:len(reference)//2])
                                self.assertEqual(power['terminal_sum'], count)

    def test_surplus_module_and_large_power(self):
        root = (0, 4, 0, 0, 1, 3, 3, 5, 0, 0, 0, 0)
        letters = tuple((f, -f if f < 0 else None) for f in (1, 1, 0, 0, 0, -2))
        reference = literal_cycle(root, letters, 1)
        self.assertEqual((len(reference), sum(x[-1] for x in reference)), (18, 2))
        self.assertGreater(sum(root), len(root))
        program, node = program_for(letters)
        evaluator = Evaluator(program, len(root), 1)
        actual = evaluator.recurrent(node, root)
        self.assertEqual(actual.rewards, (0, 0, 2))
        duration = 10**100+7
        laps, phase = divmod(duration, len(reference))
        result = actual.advance(duration)
        self.assertEqual(result['endpoint'], reference[phase])
        self.assertEqual(result['terminal_sum'], 2*laps+sum(x[-1] for x in reference[:phase]))

    def test_astronomical_primitive_driver(self):
        idle = 10**100
        program = WordProgram()
        node = program.concat(program.letter(1), program.repeat(program.letter(0), idle))
        node = program.concat(node, program.concat(program.letter(-1), program.letter(0)))
        evaluator = Evaluator(program, 1, 1)
        cycle = evaluator.recurrent(node, (0,))
        self.assertEqual(cycle.joint_period, idle+3)
        self.assertEqual(cycle.rewards, (idle+1,))
        for duration in (0, 1, idle, idle+1, idle+2, idle+3, 7*(idle+3)+idle+2):
            laps, phase = divmod(duration, idle+3)
            result = cycle.advance(duration)
            self.assertEqual(result['endpoint'], (int(1 <= phase <= idle+1),))
            self.assertEqual(result['terminal_sum'], laps*(idle+1)+max(0, min(phase-1, idle+1)))
        self.assertEqual(evaluator.work['leaf_sweeps'], 4)
        self.assertLessEqual(evaluator.work['summary_entries'], 2*len(program.nodes))

    def test_declared_phase_can_exceed_physical_period(self):
        program = WordProgram()
        node = program.repeat(program.word((1, -1)), 2)
        cycle = Evaluator(program, 1, 1).recurrent(node, (0,))
        self.assertEqual(cycle.joint_period, 4)
        self.assertEqual([cycle.advance(t)['endpoint'] for t in range(5)],
                         [(0,), (1,), (0,), (1,), (0,)])

    def test_deep_circuit_does_not_require_recursive_replay(self):
        program = WordProgram()
        node = program.word(0 for _ in range(5000))
        evaluator = Evaluator(program, 1, 0)
        cycle = evaluator.recurrent(node, (0,))
        self.assertEqual(cycle.joint_period, 5000)
        self.assertEqual(cycle.advance(4999)['terminal_sum'], 0)
        self.assertEqual(evaluator.work['leaf_sweeps'], 1)

    def test_head_demands_rejection_and_construction_budget(self):
        program = WordProgram()
        free, reset, drain = program.letter(0), program.letter(0, 0), program.letter(-1)
        evaluator = Evaluator(program, 1, 2)
        self.assertIsNotNone(evaluator.recurrent(free, (1,)))
        self.assertIsNone(evaluator.recurrent(reset, (1,)))
        self.assertIsNone(evaluator.summary(drain, (2,)))
        with self.assertRaises(ValueError):
            evaluator.recurrent(drain, (1,))
        node = program.word((1, -1))
        limited = Evaluator(program, 1, 1, max_entries=1)
        with self.assertRaises(ConstructionBudgetExceeded):
            limited.recurrent(node, (0,))
        self.assertEqual(limited.work['summary_entries'], 1)
        self.assertEqual(limited.work.get('leaf_sweeps', 0), 0)

    def test_invalid_inputs(self):
        for width, cap in ((0, 0), (True, 0), (1, -1), (1, True)):
            with self.assertRaises(ValueError):
                staircase(width, cap)
        program = WordProgram()
        for flux, required in ((2, None), (True, None), (-2, 1), (1, 0), (0, 1)):
            with self.assertRaises(ValueError):
                program.letter(flux, required)
        node = program.letter(0)
        evaluator = Evaluator(program, 1, 1)
        for length in (-1, True, 0.5, 2):
            with self.assertRaises(ValueError):
                evaluator.prefix(node, (0,), length)
        for root in ((), (True,), (-1,)):
            with self.assertRaises(ValueError):
                evaluator.recurrent(node, root)
        with self.assertRaises(ValueError):
            evaluator.recurrent(0, (0,))


if __name__ == '__main__':
    unittest.main()

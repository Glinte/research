from unittest import TestCase

from mass_kernel_counter import LiftedEven, Reduced
from mass_kernel_lift import Segment, reserve, transition
from snaperz import reference_count
from wall_even import Even
from wall_stacks import Count


def names(table, m):
    todo = [()]
    while todo:
        x = todo.pop()
        yield x
        todo.extend(x+(v,) for v in range(table.label(x).length(m)))


class CounterTest(TestCase):
    def test_powers_stop_at_lower_cost(self):
        r = Reduced()
        for m in range(2, 7):
            for x in names(r, m):
                if not r.label(x).length(m):
                    continue
                for budget in (0, 1, 5, 23):
                    expected = Segment(x)
                    while True:
                        step = transition(r, m, expected.end, induced=True)
                        if expected.debit+step.debit > budget:
                            break
                        expected = expected.then(step)
                        if r.label(expected.end).cost < m:
                            break
                    self.assertEqual(r.through(m, x, budget), expected)

    def test_every_label_and_edge(self):
        direct = Even()
        for cap in (0, 2, 7):
            table = LiftedEven(cap)
            for m in range(1, 8):
                for x in names(direct, m):
                    self.assertEqual(table.label(x), direct.label(x))
                    self.assertEqual(table.outside(m, x), direct.outside(m, x))
                    if direct.label(x).length(m):
                        self.assertEqual(table.inside(m, x), direct.inside(m, x))

    def test_nested_lifts(self):
        direct = Even()
        nested = exits = 0
        for cap in (2, 4, 8):
            table = LiftedEven(cap)
            for m in range(2, 9):
                for x in names(direct, m):
                    label = direct.label(x)
                    if label.cost != m or not label.span:
                        continue
                    steps = [table.reduced.through(j, x[k+1:], x[k]).steps
                             for k, j in table.lifts(m, x)]
                    if steps:
                        self.assertEqual(steps[0], max(steps))
                    nested += len(steps) > 1
                    arc = table.jump(m, x)
                    if arc is None:
                        self.assertEqual(max(steps, default=0), 0)
                        continue
                    self.assertEqual(arc.steps, steps[0])
                    expected = Segment(x)
                    for _ in range(arc.steps):
                        expected = expected.then(transition(
                            direct, m, expected.end, induced=True))
                    self.assertEqual(arc, expected)
                    self.assertEqual(reserve(direct, x), reserve(direct, arc.end))
                    if direct.label(arc.end).cost == m:
                        self.assertIsNone(table.jump(m, arc.end))
                    else:
                        exits += 1
        self.assertGreater(nested, 0)
        self.assertGreater(exits, 0)

    def test_packed(self):
        for cap in (0, 3, 12):
            table = LiftedEven(cap)
            for n in range(2, 37, 2):
                count = table.count(n)
                reference = reference_count(n)
                self.assertEqual(count.period, reference["period"])
                self.assertEqual(count.pulses(n), reference["pulses"])
                self.assertLessEqual(table.work.lifts, table.work.direct)
        other = LiftedEven(12)
        self.assertEqual(other.count(42), Count(185444, 524, 524))
        self.assertGreater(other.work.steps_lifted, other.work.lifts)

    def test_domain(self):
        for cap in (-1, 2.0):
            with self.assertRaises(ValueError):
                LiftedEven(cap)
        for n in (0, 3, 4.0):
            with self.assertRaises(ValueError):
                LiftedEven(2).count(n)

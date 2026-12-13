from unittest import TestCase

from mass_kernel_counter import LiftedWall
from mass_kernel_lift import Interior, Segment, reserve, transition
from mass_kernel_units import Units
from peak_gap_code import decode
from snaperz import reference_count, sweep
from wall_even import Even
from wall_stacks import Count, Stacks


def names(table, m):
    todo = [()]
    while todo:
        x = todo.pop()
        yield x
        if m > table.label(x).cost:
            todo.extend(x+(v,) for v in range(table.label(x).length(m)))


class UnitTest(TestCase):
    def test_paired(self):
        paired, direct = Units(), Even()
        for m in range(1, 8):
            todo = [()]
            while todo:
                x = todo.pop()
                self.assertEqual(paired.label(x), direct.label(x))
                self.assertEqual(paired.outside(m, x), direct.outside(m, x))
                if n := paired.label(x).length(m):
                    self.assertEqual(paired.inside(m, x), direct.inside(m, x))
                    todo.extend(x+(v,) for v in range(n))

    def test_raw(self):
        raw, direct = Units(2), Stacks()
        lifted = LiftedWall(8)
        nested = exits = 0
        for m in range(2, 11):
            for x in names(raw, m):
                label = raw.label(x)
                self.assertEqual(label.mate, direct.turn(x))
                self.assertEqual((label.cost, label.span), direct.birth(x))
                self.assertEqual(label, lifted.label(x))
                self.assertEqual(raw.outside(m, x), direct.outside(m, x))
                self.assertEqual(lifted.outside(m, x), direct.outside(m, x))
                self.assertGreaterEqual(reserve(raw, x), reserve(raw, x[:-1]))
                one = transition(raw, m, x)
                self.assertGreaterEqual(one.debit, 0)
                self.assertLessEqual(reserve(raw, one.end), reserve(raw, x)+one.debit)
                if label.cost != m:
                    continue
                choices = [lifted.reduced.through(j, x[k+1:], x[k]).steps
                           for k, j in lifted.lifts(m, x)]
                if choices:
                    self.assertEqual(max(choices), choices[0])
                nested += len(choices) > 1
                part = lifted.jump(m, x)
                if part is None:
                    self.assertEqual(max(choices, default=0), 0)
                    continue
                expected = Segment(x)
                for _ in range(part.steps):
                    expected = expected.then(transition(raw, m, expected.end))
                self.assertEqual(part, expected)
                if raw.label(part.end).cost == m:
                    self.assertIsNone(lifted.jump(m, part.end))
                else:
                    exits += 1
        self.assertGreater(nested, 0)
        self.assertGreater(exits, 0)

    def test_raw_orbits(self):
        table = Units(2)
        for x in ((), (1,), (0, 0), (1, 2), (1, 1, 0)):
            index = Interior(table.label(x).cost, x, table=table)
            m, source, arc = index.lift((0,)*15, 137)
            expected = Segment(source)
            for _ in range(arc.steps):
                expected = expected.then(transition(table, m, expected.end))
            self.assertEqual(arc, expected)

    def test_erasure_marginals(self):
        def clock(x):
            ticks = 0
            while x:
                x = sweep(x)
                if x[-1]:
                    x = x[:-1]
                ticks += 1
            return ticks

        table = Units(2)
        for n in range(2, 19):
            start = x = (0,)*(n-2)
            total = 0
            while True:
                u = decode((1,)+sum(((0,)*v+(1,) for v in x), ()))
                step = transition(table, n, x)
                self.assertEqual(step.debit, clock(u+(1,))-clock(u))
                total += step.debit
                x = step.end
                if x == start:
                    break
            self.assertEqual(total, reference_count(n)["period"])

    def test_packed(self):
        for cap in (0, 4, 12):
            table = LiftedWall(cap)
            for n in range(1, 31):
                result = table.count(n)
                reference = reference_count(n)
                self.assertEqual(result.period, reference["period"])
                self.assertEqual(result.pulses(n), reference["pulses"])
                self.assertLessEqual(table.work.lifts, table.work.direct)
        self.assertEqual(LiftedWall(14).count(31), Count(115318, 45826, 7168))

    def test_invalid(self):
        for n in (0, -1, 4.5):
            with self.assertRaises(ValueError):
                LiftedWall(5).count(n)
        with self.assertRaises(ValueError):
            Interior(3, (0, 0), table=Units(2))
        with self.assertRaises(ValueError):
            Units(3)

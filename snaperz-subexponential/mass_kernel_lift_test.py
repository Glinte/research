from unittest import TestCase

from mass_kernel_lift import Interior, present, reserve, transition
from wall_even import Even


def names(table, m):
    todo = [()]
    while todo:
        x = todo.pop()
        yield x
        todo.extend(x+(v,) for v in range(table.label(x).length(m)))


class LiftTest(TestCase):
    def test_domain_and_charges(self):
        e = Even()
        for m in range(1, 8):
            for x in names(e, m):
                self.assertTrue(present(e, m, x))
                self.assertEqual(present(e, m-1, x), e.label(x).cost < m)
                a = reserve(e, x)
                self.assertEqual(a, reserve(e, e.label(x).mate))
                self.assertGreaterEqual(a, reserve(e, x[:-1]))
                for induced in (False, True):
                    if induced and not e.label(x).length(m):
                        continue
                    step = transition(e, m, x, induced)
                    self.assertGreaterEqual(step.debit, 0)
                    self.assertLessEqual(reserve(e, step.end), a+step.debit)

    def test_all_liftable_names(self):
        e, full = Even(), Even()
        count = 0
        for parent_mass in range(2, 6):
            for y in names(full, parent_mass):
                parent = full.label(y)
                if parent.cost < parent_mass or not parent.span:
                    continue
                for m in range(1, 9-parent_mass):
                    for x in names(e, m):
                        a = reserve(e, x)
                        for w in range(parent.span-a):
                            lifted = y+(w,)+x
                            actual = full.label(lifted)
                            label = e.label(x)
                            self.assertEqual(actual.mate,
                                             parent.mate+(parent.span-1-w-a,)+label.mate)
                            self.assertEqual(actual.cost, label.cost+parent_mass-1)
                            self.assertEqual(actual.span, label.span)
                            for induced in (False, True):
                                if induced and not label.length(m):
                                    continue
                                step = transition(e, m, x, induced)
                                if step.debit > w:
                                    continue
                                actual = transition(full, m+parent_mass-1, lifted, induced)
                                self.assertEqual(actual.end, y+(w-step.debit,)+step.end)
                                self.assertEqual(actual.ticks, step.ticks)
                                self.assertEqual(actual.positive, step.positive)
                                count += 1
        self.assertGreater(count, 100)

    def test_multiple_steps_and_orientations(self):
        e, full = Even(), Even()
        prefix = (0,)*15
        for induced in (False, True):
            for x in [(), (2,), (1, 1), (0, 0), (0, 1, 0), (0,)*6]:
                m = e.label(x).cost+1
                table = Interior(m, x, induced=induced, table=e)
                for reverse in (False, True):
                    for digit in (0, 1, 50, 80, 175):
                        mass, start, part = table.lift(prefix, digit, reverse=reverse)
                        endpoint = start
                        ticks = positive = 0
                        for _ in range(part.steps):
                            u = full.label(endpoint).mate if reverse else endpoint
                            step = transition(full, mass, u, induced)
                            endpoint = full.label(step.end).mate if reverse else step.end
                            ticks += step.ticks
                            positive += step.positive
                        self.assertEqual((endpoint, ticks, positive),
                                         (part.end, part.ticks, part.positive))

    def test_zero_debit_and_giant_quotient(self):
        e = Even()
        x = next(x for x in names(e, 5) if transition(e, 5, x).debit == 0)
        table = Interior(5, x, table=e)
        part = table.through(0)
        self.assertGreater(part.steps, 0)
        self.assertEqual(part.debit, 0)
        repeats = 1 << 1200
        actual = table.through(repeats*table.lap.ticks)
        self.assertEqual(actual, table.lap.loops(repeats).then(part))
        self.assertGreater(transition(e, 5, actual.end).debit, 0)

    def test_rejects(self):
        with self.assertRaises(ValueError):
            Interior(3, (20,))
        with self.assertRaises(ValueError):
            Interior(1, (), induced=True)
        with self.assertRaises(ValueError):
            Interior(1, ()).lift((), 0)
        with self.assertRaises(ValueError):
            Interior(2, (0,)).lift((0,)*15, 217)

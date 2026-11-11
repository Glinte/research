import unittest

from seven_boundary_bulk import compiled_rules, construction_report, controllers, first_return
from seven_boundary_bulk_audit import ordinary_return
from seven_boundary_numeric import first_return as numeric_return


class BulkRuleTests(unittest.TestCase):
    def test_unbounded_construction_and_control(self):
        report = construction_report()
        self.assertEqual(report['construction']['rules'], 64)
        self.assertEqual(report['construction']['symbolic_pre_states'], 4387)
        self.assertEqual(report['construction']['maximum_operations'], 150)
        self.assertEqual(report['construction']['maximum_clock_degree'], 2)
        self.assertEqual(report['drift_residues'], 26)
        self.assertEqual(report['periodic_residues'], 38)
        self.assertEqual(len(report['residue_cycles']), 26)
        self.assertEqual(report['maximum_controller_returns'], 12)
        self.assertEqual(report['maximum_guard'], 79)
        self.assertTrue(report['drift_weights_invariant'])

    def test_ordinary_return_for_every_rule(self):
        for residues in compiled_rules()[0]:
            point = tuple(64+r for r in residues)
            self.assertEqual(first_return(*point), ordinary_return(*point))

    def test_binary_numeric_controls(self):
        for residues in compiled_rules()[0]:
            point = tuple(64+r+4*(i+1)*2**1000 for i, r in enumerate(residues))
            self.assertEqual(first_return(*point), numeric_return(*point))

    def test_controller_prefixes_and_weights(self):
        for residues, program in controllers().items():
            source = tuple(128+r for r in residues)
            point = source
            totals = dict(clock=0, visits=0, returns=0)
            for prefix in program.prefixes:
                self.assertEqual(point, tuple(source[i]+d for i, d in prefix))
                step = first_return(*point)
                point = tuple(step['endpoint'][i] for i in (2, 4, 5))
                for target, field in (('clock', 'elapsed'), ('visits', 'terminal_visits'),
                                      ('returns', 'head_one_returns')):
                    totals[target] += step[field]
            self.assertEqual(point, tuple(v+d for v, d in zip(source, program.shift)))
            from seven_boundary_symbolic import evaluate
            self.assertEqual(totals, {name: evaluate(polynomial, source)
                                      for name, polynomial in program.weights.items()})

    def test_input_guard(self):
        for point in ((63, 64, 64), (64, True, 64), (64, 64, 63), (64, 64, 64.0)):
            with self.assertRaises(ValueError):
                first_return(*point)


if __name__ == '__main__':
    unittest.main()

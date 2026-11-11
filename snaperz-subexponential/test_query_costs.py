import unittest

from erasure_profiles import ProfileEngine, ProfileLimit
from query_costs import METRICS, ObserverLimit, QueryCostEngine
from snaperz import states


class QueryCostTests(unittest.TestCase):
    def test_observer_preserves_schedule_and_answers(self):
        for rule in ('largest', 'balanced'):
            plain, probe = ProfileEngine(cut_rule=rule), QueryCostEngine(cut_rule=rule)
            for n in range(1, 7):
                for source in states(n):
                    self.assertEqual(probe.code(source), plain.code(source))
                    for horizon in (0, 1, 7, 101):
                        self.assertEqual(probe.power(source, horizon), plain.power(source, horizon))
            self.assertEqual(probe.work, plain.work)
            probe.assert_partition()
            report = probe.report()
            for metric in METRICS:
                self.assertEqual(sum(g[metric] for g in report['groups'].values()),
                                 plain.work[metric])

    def test_nested_origin_and_repeated_literals(self):
        probe = QueryCostEngine(power_cache=False)
        source = (1,) * 16 + (2, 2, 0, 0)
        probe.power(source, 451)
        probe.power(source, 451)
        probe.assert_partition()
        origin = next(row for row in probe.report()['top_origins']
                      if row['prefix'] == (1,) * 16 and row['horizon'] == 435)
        self.assertEqual(origin['events'], tuple(range(436, 452)))
        self.assertGreater(probe.report()['overlap']['repeat_sweeps'], 0)

    def test_caps_unwind_and_do_not_return_answers(self):
        for options, error in ((dict(sweep_cap=0), ProfileLimit),
                               (dict(operation_cap=100), ProfileLimit),
                               (dict(observer_record_cap=0), ObserverLimit),
                               (dict(observer_operation_cap=100), ObserverLimit)):
            probe = QueryCostEngine(**options)
            with self.assertRaises(error):
                probe.power((1,) * 16 + (2, 2, 0, 0), 451)
            self.assertFalse(probe.frames)
            self.assertFalse(probe.jump_contexts)
            self.assertEqual(probe.depth, 0)
            probe.assert_partition()


if __name__ == '__main__':
    unittest.main()

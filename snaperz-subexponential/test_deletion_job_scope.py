import hashlib
import json
from pathlib import Path
import unittest

from deletion_job_scope import cycle_scope, erasure_scope, return_family_scope
from eroding_prefix import ErasureClassifier
from snaperz import states, sweep
from terminal_observation import closed_cycle


class DeletionJobScopeTests(unittest.TestCase):
    def test_cycle_membership_and_first_event_against_literal_tuple_sweeps(self):
        for n in range(1, 7):
            root = (n,)+(0,)*(n-1)
            for state in states(n):
                orbit = closed_cycle(state)
                result = cycle_scope(state, 10000)
                self.assertEqual(result['status'], 'complete')
                self.assertEqual(result['period'], len(orbit))
                self.assertEqual(result['belongs_to_same_width_canonical_cycle'], root in orbit)
                self.assertEqual(result['maximum_head'], max(x[0] for x in orbit))
                event = next((t for t in range(1, len(orbit)+1) if orbit[t % len(orbit)][-1]), None)
                self.assertEqual(result['first_deletion_time'], event)
                if event is not None:
                    self.assertEqual(result['first_deletion_endpoint'], orbit[event % len(orbit)][:-1])

    def test_erasure_and_incomplete_results(self):
        classifier = ErasureClassifier()
        for n in range(1, 7):
            for state in states(n):
                core, time = classifier.classify(state)
                record = erasure_scope(state, 100)
                if core == 0:
                    self.assertEqual(record['status'], 'empty')
                    self.assertEqual(record['erasure_time'], time)
                else:
                    self.assertEqual(record['status'], 'sweep_limit')
                    self.assertIsNone(record['erasure_time'])
        limited = cycle_scope((6, 0, 0, 0, 0, 0), 1)
        self.assertEqual(limited['status'], 'sweep_limit')
        self.assertNotIn('period', limited)
        self.assertNotIn('belongs_to_same_width_canonical_cycle', limited)

    def test_saved_jobs_and_independent_family_periods(self):
        directory = Path(__file__).with_name('results')
        result = json.loads(directory.joinpath('deletion-job-scope.json').read_text())
        source = directory.joinpath(result['source_artifact']).read_bytes()
        self.assertEqual(hashlib.sha256(source).hexdigest(), result['source_sha256'])
        expected = ((50, 439822, True, 50), (42, 228794, False, 28), (48, 540550, False, 32))
        for record, (width, period, canonical, max_head) in zip(result['jobs'], expected):
            self.assertEqual(len(record['state']), width)
            cycle = record['cycle']
            self.assertEqual(cycle['period'], period)
            self.assertEqual(cycle['terminal_period'], period)
            self.assertEqual(cycle['belongs_to_same_width_canonical_cycle'], canonical)
            self.assertEqual(cycle['maximum_head'], max_head)
            self.assertEqual(record['erasure']['status'], 'empty')
            self.assertEqual(record['erasure']['deletion_times'][0], record['saved_wait'])
            family = return_family_scope(cycle['first_section']['state'])
            self.assertEqual(json.loads(json.dumps(family)), record['independent_return_family'])
            self.assertEqual(family['return_steps'], cycle['sixteen_zero_section_visits'])
        self.assertEqual(result['noncanonical_job_wait_total'], 141946)


if __name__ == '__main__':
    unittest.main()

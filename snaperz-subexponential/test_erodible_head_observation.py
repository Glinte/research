"""Independent tuple-gate and literal-erasure replay of the saved aliases."""

import json
from pathlib import Path
import unittest

from arithmetic_return_family import Family, decode_canonical
from erodible_head_observation import PAIRS, certify
from first_deletion_obstruction import literal_event
from snaperz import sweep


class ErodibleHeadObservationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.certificate = certify()

    def test_independent_complete_cycles_and_erasure(self):
        for pair in self.certificate['pairs'].values():
            orbits = []
            for record in pair['states']:
                initial = tuple(record['physical_state'])
                state, orbit = initial, []
                for _ in range(record['state_period']):
                    self.assertNotIn(state, orbit)
                    orbit.append(state)
                    state = sweep(state)
                self.assertEqual(state, initial)
                self.assertEqual(orbit[len(orbit)//2][-1], record['midpoint_bit'])
                time, endpoint = literal_event(initial, len(orbit))
                self.assertEqual(time, record['first_deletion_time'])
                self.assertEqual(endpoint[:-1], tuple(record['first_deletion_endpoint']))
                state = initial
                for _ in range(record['erasure_horizon']):
                    self.assertTrue(state)
                    state = sweep(state)
                    if state[-1] == 1:
                        state = state[:-1]
                self.assertEqual(state, ())
                orbits.append(orbit)
            for t in range(pair['comparison_sweeps']):
                left, right = (orbit[t % len(orbit)] for orbit in orbits)
                self.assertEqual(left[:16], right[:16])

    def test_small_return_identities_and_missing_observables(self):
        family = Family(31, 435)
        for initial, target, clock in (
            ((2, 2, 0, 0), (2, 0, 1, 1), 468),
            ((2, 0, 1, 1), (2, 2, 0, 0), 468),
            ((2, 1, 0, 1), (2, 1, 0, 1), 468),
            ((1, 1, 1, 1), (3, 1, 0, 0), 467),
            ((3, 1, 0, 0), (1, 2, 1, 0), 469),
            ((1, 2, 1, 0), (3, 0, 1, 0), 467),
            ((3, 0, 1, 0), (1, 1, 1, 1), 469),
        ):
            self.assertEqual(family.step(initial), (target, clock))
            physical = decode_canonical(initial, 16)
            for _ in range(clock):
                physical = sweep(physical)
            self.assertEqual(physical, decode_canonical(target, 16))
        pairs = self.certificate['pairs']
        clock_pair = pairs['clock_and_period']['states']
        self.assertEqual([r['state_period'] for r in clock_pair], [936, 468])
        self.assertEqual([r['first_deletion_time'] for r in clock_pair], [19, 1])
        self.assertEqual([r['erasure_horizon'] for r in clock_pair], [468, 468])
        midpoint_pair = pairs['midpoint_with_period_supplied']['states']
        self.assertEqual([r['state_period'] for r in midpoint_pair], [1872, 1872])
        self.assertEqual([r['midpoint_bit'] for r in midpoint_pair], [0, 1])
        self.assertEqual([r['erasure_horizon'] for r in midpoint_pair], [467, 467])
        self.assertTrue(all(r['maximum_head'] < 20 for pair in pairs.values()
                            for r in pair['states']))

    def test_saved_certificate_matches_replay(self):
        path = Path(__file__).with_name('results')/'erodible-head-observation.json'
        self.assertEqual(json.loads(path.read_text()),
                         json.loads(json.dumps(self.certificate)))
        self.assertEqual(set(self.certificate['pairs']), set(PAIRS))


if __name__ == '__main__':
    unittest.main()

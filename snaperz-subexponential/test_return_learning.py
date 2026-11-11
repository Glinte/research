"""Independent physical labels, cyclic closure, and leakage checks."""

import unittest

from arithmetic_return_family import Family
from return_learning import collision_audit, features, induced_rows, section
from snaperz import states, sweep


def physical_visits(width):
    root = (width,) + (0,) * (width - 1)
    x, time, visits = root, 0, []
    while True:
        if x[0] >= 17 and x[1:17] == (0,) * 16:
            tail = x[17:]
            for _ in range(15):
                tail = sweep(tail)
            visits.append({"width": width, "time": time, "state": (x[0] - 16,) + tail})
        x, time = sweep(x), time + 1
        if x == root:
            break
    return visits, {"width": width, "period": time, "visits": len(visits), "status": "complete"}


class LearningDataTests(unittest.TestCase):
    def test_independent_physical_labels_and_family_successors(self):
        for width in range(18, 27):
            visits, lap = physical_visits(width)
            for a, b in zip(visits, visits[1:] + visits[:1]):
                after, duration = Family(31, 435).step(a["state"])
                self.assertEqual(after, b["state"])
                self.assertEqual(duration, (b["time"] - a["time"]) % lap["period"] or lap["period"])
            rows = induced_rows(visits, lap)
            self.assertEqual(sum(r["duration"] for r in rows), lap["period"])
            self.assertEqual(sum(r["family_steps"] for r in rows), len(visits))

    def test_known_same_head_witness_and_exact_last_to_root(self):
        visits, lap = physical_visits(23)
        rows = induced_rows(visits, lap)
        self.assertEqual([r["duration"] for r in rows], [473, 935, 467])
        self.assertEqual([r["family_steps"] for r in rows], [1, 2, 1])
        self.assertEqual(rows[-1]["next_state"], visits[0]["state"])
        self.assertIsNotNone(collision_audit(rows)["duration_witness"])
        self.assertIsNone(collision_audit(rows, prefix=2)["duration_witness"])

    def test_capped_laps_supply_no_cyclic_labels(self):
        visits, lap = physical_visits(23)
        self.assertEqual(induced_rows(visits[:-1], {**lap, "status": "capped", "period": None}), [])
        with self.assertRaises(ValueError):
            induced_rows(visits[:-1], lap)
        with self.assertRaises(ValueError):
            induced_rows(visits, {**lap, "period": lap["period"] + 1})

    def test_censored_lap_keeps_only_observed_complete_excursions(self):
        visits, lap = physical_visits(23)
        capped = {**lap, "status": "capped", "period": None}
        rows = induced_rows(visits, capped, include_censored=True)
        self.assertEqual([r["duration"] for r in rows], [473, 935])
        # Stop while outside the union: the next excursion is not observed.
        truncated = induced_rows(visits[:3], {**capped, "visits": 3}, include_censored=True)
        self.assertEqual([r["duration"] for r in truncated], [473])

    def test_feature_domain_and_no_floating_values(self):
        keys = None
        for dimension in range(2, 8):
            for x in states(dimension):
                if section(x) is None:
                    continue
                f = features(x, prefix=8, summaries=True)
                self.assertTrue(all(type(v) is int for v in f.values()))
                self.assertEqual(f["dimension"], dimension)
                self.assertEqual(sum(section(x)[1]), dimension - 1)
                if keys is not None:
                    self.assertEqual(tuple(f), keys)
                keys = tuple(f)


if __name__ == "__main__":
    unittest.main()

from collections import Counter
import json
from pathlib import Path
import unittest

from event_fiber_counting import endpoint_table
from first_deletion_obstruction import guarded_phase
from inverse_silence_counting import easy_fibre_clock
from physical_event_rank import audit_width, event_witness
from snaperz import states


class PhysicalEventRankTests(unittest.TestCase):
    def test_first_events_and_all_crosses(self):
        for r in range(1, 6):
            for power, padding in ((6*r+1, 0), (6*r+2, 3)):
                row = audit_width(r, power, padding)
                self.assertEqual(row['identity_submatrix_size'], 2**r)
                self.assertEqual(row['cross_pairs_checked'], 4**r)
                self.assertEqual(row['all_output_fibre_clocks'], 2*power)

    def test_guard_clock_identity_with_independent_forward_fibres(self):
        # The guard's scalar identity applies to arbitrary Catalan inner
        # endpoints, independently of the large physical rank witnesses.
        for k in (1, 2):
            for m in range(1, 4):
                n = m+2*k+4
                table, _ = endpoint_table(n)
                clocks = Counter(table.values())
                for endpoint in states(m):
                    target = guarded_phase(endpoint, k, k)
                    self.assertEqual(clocks[target], 2*k)
                    self.assertEqual(easy_fibre_clock(target)[0], 2*k)

    def test_saved_certificates_and_section_padding(self):
        saved = json.loads((Path(__file__).with_name('results')/'physical-event-rank.json').read_text())
        self.assertEqual(audit_width(2), saved['controls'][1])
        row = event_witness((0, 1, 0), padding=7)
        self.assertEqual(row['input'][1:17], (0,)*16)
        self.assertEqual(row['width'], 49*3+32+7)


if __name__ == '__main__':
    unittest.main()

import unittest

from binary_power_rank import audit_width, rank_witness
from binary_sweep_transducer import is_dyck


class BinaryPowerRankTests(unittest.TestCase):
    def test_catalan_only_identity_submatrices_and_padding(self):
        for k, size in ((2, 2), (3, 3), (4, 6), (5, 10), (6, 20)):
            for padding in (0, 4):
                record = audit_width(k, padding)
                self.assertEqual(record["identity_submatrix_size"], size)
                self.assertEqual(record["valid_cross_pairs_checked"], size*size)
                self.assertEqual(record["cut"], 11*k+1)

    def test_equal_weight_is_required_for_the_catalan_output_promise(self):
        low, high = rank_witness("RRRR"), rank_witness("SSSS")
        self.assertFalse(is_dyck(low["output_head"] + high["output_tail"]))
        self.assertFalse(is_dyck(high["output_head"] + low["output_tail"]))
        self.assertTrue(is_dyck(low["output_head"] + low["output_tail"]))
        self.assertTrue(is_dyck(high["output_head"] + high["output_tail"]))


if __name__ == "__main__":
    unittest.main()

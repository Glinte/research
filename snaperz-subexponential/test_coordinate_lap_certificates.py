import itertools
import random
import unittest
from dataclasses import replace

from annotated_circuit_obstruction import WordGrammar, WordNode
from coordinate_lap_certificates import (FiniteField, LapCertificate, Work, block_streams,
                                         certificate_schema, explicit_cycle, gate_slacks,
                                         grammar_word, irreducible, reference_certificate,
                                         sparse_defect_certificate, verify_lap)
from snaperz import catalan_number, reference_count, sweep


def stitched_certificate(n, foreign, repetitions):
    canonical_rows = explicit_cycle((n,)+(0,)*(n-1))
    foreign_rows = explicit_cycle(tuple(foreign))
    grammar = WordGrammar()
    canonical = block_streams(grammar, canonical_rows)
    other = block_streams(grammar, foreign_rows)
    roots = {name: grammar.join(root, grammar.power(other[name], repetitions))
             for name, root in canonical.items()}
    return LapCertificate(n, len(canonical_rows)+repetitions*len(foreign_rows), grammar, roots, {})


class PointOneRandom(random.Random):
    """Deliberately nonuniform evaluation: a negative soundness control."""
    def randrange(self, *args, **kwargs):
        if len(args) == 2 and args[1] > 1000:
            return 1
        return super().randrange(*args, **kwargs)


class CoordinateLapTests(unittest.TestCase):
    def test_irreducibility_counts_and_field_arithmetic(self):
        for q, degree, expected in ((2, 2, 1), (2, 3, 2), (2, 4, 3), (3, 2, 3), (3, 3, 8)):
            count = 0
            for coefficients in itertools.product(range(q), repeat=degree):
                work = Work(100000)
                modulus = coefficients+(1,)
                if not irreducible(modulus, q, work):
                    continue
                count += 1
                field = FiniteField(q, modulus, work)
                for index in range(1, field.order):
                    value = field.element(index)
                    self.assertEqual(field.mul(value, field.power(value, field.order-2)), field.one)
                    power, total = field.geometric(value, 17)
                    direct, summation = field.one, field.zero
                    for _ in range(17):
                        summation = field.add(summation, direct)
                        direct = field.mul(direct, value)
                    self.assertEqual((power, total), (direct, summation))
            self.assertEqual(count, expected)
        # X^4+X^2+1 is a repeated irreducible square over F_2, not irreducible.
        self.assertFalse(irreducible((1, 0, 1, 0, 1), 2, Work(10000)))

    def test_slack_alphabets_force_exact_local_gate(self):
        for n in range(2, 7):
            bounds, _ = certificate_schema(n)
            for u in range(n+1):
                for b in range(n-u+1):
                    for f in range(-n, 2):
                        for branch in range(3):
                            z, r, p = (int(branch == j) for j in range(3))
                            slacks = gate_slacks(n, u, f, b, z, r, p)
                            valid = all(bounds[f"{name}:0"][0] <= value <= bounds[f"{name}:0"][1]
                                        for name, value in slacks.items())
                            expected_branch = 0 if u == 0 else 1 if u == 1 else 2
                            expected_flow = 0 if u == 0 else -b if u == 1 else 1
                            self.assertEqual(valid, branch == expected_branch and f == expected_flow)

    def test_canonical_counts_and_all_equations_without_materialization(self):
        for n in (1, 2, 3, 4, 5, 6, 8, 12, 16, 20):
            certificate = reference_certificate(n)
            certificate.grammar.materialize = lambda *args, **kwargs: self.fail("verifier expanded a word")
            result = verify_lap(certificate, security_bits=24, rng=random.Random(n))
            self.assertEqual(result["status"], "accepted_probabilistically")
            self.assertEqual({key: result[key] for key in ("period", "epsilon", "pulses")}, reference_count(n))
            self.assertEqual(result["streams"], 15*n-14)
            self.assertEqual(result["checked_identities"], 12*(n-1)+1)
            bound = result["false_acceptance_bound_if_fresh_uniform"]
            self.assertLessEqual(bound["numerator"]*(1 << 24), bound["denominator"])
            self.assertGreater(result["field"]["characteristic"], result["field"]["coefficient_bound"])

    def test_every_supplied_stream_is_checked(self):
        original = reference_certificate(4)
        bounds, _ = certificate_schema(4)
        for index, (name, root) in enumerate(original.streams.items()):
            values = list(original.grammar.materialize(root))
            lo, hi = bounds[name]
            values[0] = values[0]+1 if values[0] < hi else lo
            grammar = WordGrammar()
            roots = {key: grammar_word(grammar, values if key == name else original.grammar.materialize(value))
                     for key, value in original.streams.items()}
            mutated = replace(original, grammar=grammar, streams=roots)
            result = verify_lap(mutated, security_bits=16, rng=random.Random(index))
            self.assertEqual(result["status"], "rejected", (name, result))
            if result["reason"] == "violated_identity":
                witness = result["witness"]
                self.assertNotEqual(witness["integer_residual"], 0)
                self.assertEqual(witness["integer_residual"], witness["constant"]+sum(
                    term["coefficient"]*grammar.at(roots[term["stream"]], term["time"])
                    for term in witness["operands"]))

    def test_primitivity_format_and_budgets_are_independent_checks(self):
        certificate = reference_certificate(4)
        doubled = {name: certificate.grammar.power(root, 2) for name, root in certificate.streams.items()}
        result = verify_lap(replace(certificate, horizon=12, streams=doubled))
        self.assertEqual(result["reason"], "nonunique_root_head")
        malformed = reference_certificate(4)
        malformed.grammar.nodes[0] = replace(malformed.grammar.nodes[0], length=2)
        self.assertEqual(verify_lap(malformed)["reason"], "invalid_node_length")
        malformed = reference_certificate(4)
        malformed.grammar.nodes[0] = WordNode(None, 0, 0, 1)
        self.assertEqual(verify_lap(malformed)["reason"], "invalid_DAG_edge")
        for options, reason in (({"max_nodes": 1}, "certificate_size_budget"),
                                ({"max_algebra_operations": 1}, "algebra_operation_budget")):
            result = verify_lap(reference_certificate(4), rng=random.Random(5), **options)
            self.assertEqual((result["status"], result["reason"]), ("inconclusive", reason))
            self.assertNotIn("period", result)

        class ReducibleRandom:
            def randrange(self, *args):
                return 1 if len(args) == 2 else 0

        result = verify_lap(reference_certificate(4), security_bits=32,
                            rng=ReducibleRandom(), max_field_trials=1)
        self.assertEqual((result["status"], result["reason"]),
                         ("inconclusive", "irreducible_search_budget"))
        self.assertNotIn("period", result)

    def test_false_join_passes_aggregate_counts_but_random_point_detects_it(self):
        certificate = stitched_certificate(4, (1, 2, 1, 0), 2)
        # At z=1, the two erroneous joins cancel in every sum over time.
        blinded = verify_lap(certificate, security_bits=16, rng=PointOneRandom(7))
        self.assertEqual(blinded["status"], "accepted_probabilistically")
        for seed in range(6):
            result = verify_lap(certificate, security_bits=16, rng=random.Random(seed))
            self.assertEqual((result["status"], result["reason"]), ("rejected", "violated_identity"))
            self.assertTrue("advance" in result["identity"])
            self.assertIn(result["witness"]["time"], (5, 11))

    def test_localization_checks_cyclic_edge_and_preserves_completed_rejection(self):
        rows = explicit_cycle((4, 0, 0, 0))[:5]
        grammar = WordGrammar()
        certificate = LapCertificate(4, 5, grammar, block_streams(grammar, rows), {})
        result = verify_lap(certificate, security_bits=16, rng=random.Random(5))
        self.assertEqual(result["status"], "rejected")
        self.assertEqual(result["witness"]["time"], 4)
        self.assertEqual(result["witness"]["integer_residual"], 3)
        baseline = verify_lap(certificate, security_bits=16, rng=random.Random(5), localize_rejection=False)
        budgeted = verify_lap(certificate, security_bits=16, rng=random.Random(5),
                              max_algebra_operations=sum(baseline["work"].values()))
        self.assertEqual(budgeted["status"], "rejected")
        self.assertEqual(budgeted["witness_status"], "inconclusive: algebra_operation_budget")
        self.assertNotIn("period", budgeted)

    def test_two_defect_family_uses_no_complete_canonical_lap(self):
        for n in (4, 8, 16, 32):
            certificate = sparse_defect_certificate(n)
            self.assertFalse(certificate.construction["canonical_lap_enumerated"])
            self.assertLessEqual(catalan_number(n)-certificate.horizon, 2)
            self.assertLess(len(certificate.grammar.nodes), 100*n*n)
            result = verify_lap(certificate, security_bits=16, rng=random.Random(n))
            self.assertEqual(result["status"], "rejected")
            self.assertIn(result["witness"]["time"], (n-1, certificate.horizon-1))
            if n == 4:
                rows = [tuple(certificate.grammar.at(certificate.streams[f"x:{i}"], t)
                              for i in range(n)) for t in range(certificate.horizon)]
                self.assertEqual([t for t, row in enumerate(rows)
                                  if sweep(row) != rows[(t+1) % len(rows)]], [n-1, len(rows)-1])


if __name__ == "__main__":
    unittest.main()

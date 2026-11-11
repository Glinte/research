"""Catalan-only identity submatrices for the powered sweep relation.

The proof uses a common-weight subset of the binary transducer witnesses.
Every cross-spliced input AND output is Catalan, including off-diagonal
pairs, so no behavior outside the promised domain is used.
"""

from itertools import combinations
import json
from math import comb
from pathlib import Path

from binary_sweep_transducer import (binary_power, cascade_feed, decode_composition,
                                     encode_catalan, is_dyck, witness)
from snaperz import sweep


def rank_witness(signature, padding=0):
    signature = tuple(signature)
    base = witness(signature)
    k, prefix = len(signature), base["prefix"]
    after, emitted = cascade_feed(("N",)*k, prefix)
    assert after == signature
    balanced_tail = "10" * (padding + 1)
    input_tail = "1"*k + "0"*(4*k+1) + balanced_tail
    after, zero_response = cascade_feed(signature, "0"*(4*k+1))
    assert after == ("N",)*k and len(zero_response) == 5*k+1
    output_head = emitted + "1"*k
    output_tail = zero_response + binary_power(balanced_tail, k)
    assert len(output_head) == len(prefix) == 11*k+1
    source, target = prefix + input_tail, output_head + output_tail
    assert is_dyck(source) and is_dyck(target)
    assert len(source) == len(target) == 2*(8*k+2+padding)
    assert binary_power(source, k) == target
    return {"signature": "".join(signature), "power": k,
            "width": 8*k+2+padding, "cut": len(prefix),
            "input_head": prefix, "output_head": output_head,
            "input_tail": input_tail, "output_tail": output_tail}


def signatures(k, weight):
    for positions in combinations(range(k), weight):
        chosen = set(positions)
        yield tuple("S" if i in chosen else "R" for i in range(k))


def audit_width(k, padding=0, all_crosses=True):
    weight = k // 2
    records = [rank_witness(s, padding) for s in signatures(k, weight)]
    assert len(records) == comb(k, weight)
    assert len({r["input_tail"] for r in records}) == 1
    assert len({r["output_tail"] for r in records}) == len(records)
    assert len({r["output_head"].count("1") for r in records}) == 1
    for record in records:
        source = record["input_head"] + record["input_tail"]
        state = decode_composition(source)[:-1]
        for _ in range(k):
            state = sweep(state)
        assert encode_catalan(state) == record["output_head"] + record["output_tail"]
    checked = 0
    if all_crosses:
        for i, row in enumerate(records):
            actual = row["output_head"] + row["output_tail"]
            for j, column in enumerate(records):
                candidate = row["output_head"] + column["output_tail"]
                assert is_dyck(candidate)
                assert (candidate == actual) == (i == j)
                checked += 1
    return {"power": k, "width": records[0]["width"], "cut": records[0]["cut"],
            "S_weight": weight, "identity_submatrix_size": len(records),
            "literal_power_checks": len(records),
            "literal_sweep_evaluations": k*len(records),
            "literal_gate_evaluations": k*len(records)*(records[0]["width"]-1),
            "valid_cross_pairs_checked": checked}


def audit():
    return {"theorem": "Spatial rank >= binomial(k,floor(k/2)) over every field for A_n^k when n>=8k+2",
            "promise": "both input and output are valid Catalan words",
            "audits": [audit_width(k) for k in range(1, 11)],
            "padded_audits": [audit_width(k, padding=3) for k in (3, 5, 7)],
            "large_single_witnesses": [rank_witness("SR"*32), rank_witness("SR"*64, padding=5)],
            "limitations": ["full powered relation, not canonical-only or scalar counting",
                            "spatial linear factorization, not arbitrary nonlinear implicit circuits",
                            "not a canonical-period lower bound"]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2) + "\n")

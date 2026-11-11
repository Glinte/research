"""Reproduce explicit rooted lookahead witnesses; charge every reference lap."""

import hashlib
import json
from pathlib import Path

from fixed_lookahead_obstruction import rooted_family, rooted_witness, verify_strip


def audit():
    certificates = []
    cases = ((1, 14, (2, 3), None), (2, 14, (3, 4), None),
             (3, 16, (4, 5), None), (4, 16, (5, 6), None),
             (5, 16, (6, 7, 8, 9), None), (6, 27, (7, 8, 9), None),
             (16, 50, (17, 18, 19), (18, 19)))
    for depth, width, bank, blocks in cases:
        family = rooted_family(depth, width, bank, blocks)
        checks = []
        head_hashes = set()
        for name, bits in (("all_zero", (0,)*family.choices),
                           ("all_one", (1,)*family.choices),
                           ("alternating", tuple(i % 2 for i in range(family.choices)))):
            rows = rooted_witness(family, bits)
            check = verify_strip(rows, depth, width)
            assert rows[0] == (width,)+(0,)*depth
            assert check["root_head_visits"] == 1
            digest = hashlib.sha256(bytes(row[0] for row in rows)).hexdigest()
            head_hashes.add(digest)
            checks.append({"choice_word": name, **check, "head_sha256": digest})
        assert len(head_hashes) == min(3, 1 << family.choices)
        certificates.append({**family.summary(), "sampled_witness_checks": checks})
    here = Path(__file__).resolve().parent
    names = ("fixed_lookahead_obstruction.py", "fixed_lookahead_audit.py", "snaperz.py")
    return {"description": "Fixed spatial lookahead, including root anchoring and primitive histories",
            "rooted_families": certificates,
            "source_sha256": {name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in names},
            "limitations": [
                "Full reference cycles are computed and charged, not supplied by a fast period oracle",
                "Sampled witnesses check the implementation; the family count follows from the theorem",
                "A finite bank does not establish the eventual gcd of all canonical periods",
                "Rooted exponential families use supplied period twice the actual canonical period",
                "No complete spatial suffix exists for these rooted false positives",
                "The obstruction concerns explicit profiles after fixed spatial lookahead",
                "Symbolic families, growing depth, global suffix checks, and scalar algorithms remain open",
            ]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+"\n")

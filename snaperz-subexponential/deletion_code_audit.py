"""Reproducible full-cost comparison of exact deletion-code counters."""

import json
from pathlib import Path

from deletion_code_counter import code_count
from scalar_counter import streaming_count


def audit():
    rows = []
    for n in (*range(1, 33), 33, 34, 35, 36, 40, 50):
        scalar = streaming_count(n)
        baseline = code_count(n, max_queue_steps=1500000)
        separated = code_count(n, prefix_width=8, max_queue_steps=1500000)
        for result in (baseline, separated):
            assert all(result[key] == scalar[key] for key in ("period", "epsilon", "pulses"))
        rows.append({"width": n, "scalar": scalar, "batched_code": baseline,
                     "separated_prefix_code": separated})
    larger_catalogues = []
    for bound in (10, 12):
        for n in (35, 50):
            result = code_count(n, prefix_width=bound, max_queue_steps=1500000)
            expected = next(row["scalar"] for row in rows if row["width"] == n)
            assert all(result[key] == expected[key] for key in ("period", "epsilon", "pulses"))
            larger_catalogues.append(result)
    return {"scope": "exact full period and midpoint comparison with all construction charged",
            "counts": rows, "larger_prefix_catalogues": larger_catalogues,
            "limitations": ["separated-prefix clocks are proved, but no subexponential bound on total work",
                            "auxiliary code construction remains near an orbit in the larger controls",
                            "finite action-count reductions are not running-time complexity estimates"]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2) + "\n")

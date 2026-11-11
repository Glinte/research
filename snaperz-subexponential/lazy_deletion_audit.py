"""Full-cost lazy deletion-code audit, including unsuccessful compositions."""

import json
from pathlib import Path

from deletion_code_counter import code_count
from lazy_deletion_code import lazy_count
from scalar_counter import streaming_count


CONTROLS = (28, 31, 35, 40, 50)
OUTPUTS = ("period", "epsilon", "pulses")


def checked(result, scalar):
    assert all(result[key] == scalar[key] for key in OUTPUTS)
    return result


def audit():
    counts, controls, ablations = [], [], []
    for n in (*range(1, 37), 40, 50):
        scalar = streaming_count(n)
        result = checked(lazy_count(n), scalar)
        if n not in CONTROLS:
            result["work"].pop("largest_eroder_waits")
        counts.append({"width": n, "scalar": scalar, "lazy": result})
    for n in CONTROLS:
        base = next(row for row in counts if row["width"] == n)
        scalar = base["scalar"]
        controls.append({
            "width": n,
            "eager": checked(code_count(n, prefix_width=8), scalar),
            "split_eroders": checked(lazy_count(n, split_eroders=True), scalar),
            "split_all_queues": checked(lazy_count(n, split_eroders=True, split_queues=True), scalar),
        })
        print(f"verified width {n}: all three counters", flush=True)
    for n in (35, 50):
        scalar = next(row["scalar"] for row in counts if row["width"] == n)
        for name, arguments in (("exact_lookahead", {"bounded_queries": False}),
                                ("cache_all_edges", {"cache_edges": True})):
            ablations.append({"name": name, "width": n,
                              "result": checked(lazy_count(n, **arguments), scalar)})
    return {
        "scope": "complete canonical counts with construction, stream work, and cycle histories charged",
        "counts": counts, "composition_controls": controls, "ablations": ablations,
        "storage_accounting": [
            "all created stream nodes are retained deliberately; their count bounds the experiment's node storage",
            "event coordinates exclude separately reported eager control codes, queue edges, and prefix catalogue",
            "live and peak cycle histories include every suspended driven-queue generator",
            "largest eroder waits are included only for the five larger controls",
        ],
        "limitations": [
            "no subexponential bound on eager control construction or subsequent stream work",
            "lazy event storage does not remove long first-deletion waits",
            "balanced splitting saves literal gates in some finite controls but can expand the stream graph",
            "finite benchmarks neither establish an asymptotic speedup nor exclude better implicit composition",
        ],
    }


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2) + "\n")

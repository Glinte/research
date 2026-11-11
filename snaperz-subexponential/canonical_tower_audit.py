"""Audit the small root action separately from its orbit-built coordinate map."""

import argparse
import json

from canonical_tower_restriction import RootCodec, build_root_codec, invariant_size
from scalar_counter import streaming_count


def audit():
    rows = []
    for width in list(range(4, 32))+[35, 50]:
        codec = build_root_codec(width, max_parent_states=200000)
        if not isinstance(codec, RootCodec):
            rows.append(codec)
            continue
        result = codec.count()
        reference = streaming_count(width, timeout=30)
        assert reference["status"] == "verified"
        assert all(result[key] == reference[key] for key in ("period", "epsilon", "pulses"))
        if width >= 6:
            work = result["construction_work"]
            assert work["injection_sweeps"]+work["tail_sweeps"] == result["period"]-1
            assert work["gate_evaluations"] == (width-4)*(result["period"]-1)-5*(len(codec.parents)//2)
        result.update(invariant_union_states=invariant_size(width), reference=reference,
                      parent_group_collisions=len(codec.parents)-len(codec.index))
        rows.append(result)
    return {"scope": "the invariant and existence of a two-piece root order are uniform; this constructor still traverses the parent orbit",
            "rows": rows,
            "total_parent_states_constructed": sum(row["stored_parent_states"] for row in rows),
            "total_construction_gates": sum(row["construction_work"]["gate_evaluations"] for row in rows),
            "total_independent_reference_sweeps": sum(row.get("reference", {}).get("sweep_evaluations", 0) for row in rows)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    result = audit()
    with open(args.output, "w") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    for row in result["rows"]:
        if row["width"] in (16, 24, 31, 35, 50):
            print(json.dumps({key: row[key] for key in ("width", "period", "stored_parent_states", "action_isometry_pieces", "construction_work")}))
    print(json.dumps({key: result[key] for key in result if key.startswith("total_")}))

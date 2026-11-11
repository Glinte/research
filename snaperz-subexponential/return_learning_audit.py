"""Width-held-out learning experiment; model scores are not counting claims.

Run with scikit-learn==1.8.0. Inputs are the literal `states` exporter.
All configurations and splits below are fixed before examining test data.
"""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np
import sklearn
from sklearn.ensemble import RandomForestClassifier
from sklearn.tree import DecisionTreeClassifier, export_text

from return_learning import collision_audit, features, read_dataset


SPLITS = {"train": (18, 48), "validation": (49, 56),
          "test": (57, 64), "extrapolation": (65, 72)}
FEATURES = {"head_mode": (0, False), "prefix4": (4, False),
            "prefix8": (8, False), "prefix16": (16, False),
            "summary": (0, True), "prefix8_summary": (8, True)}


def independent_validation(rows, collisions):
    from arithmetic_return_family import Family, work_ledger
    from return_learning import section
    from snaperz import sweep

    by_width, checks = {}, {}
    for row in rows:
        by_width.setdefault(row["width"], []).append(row)
    for width, data in by_width.items():
        for i in (0, len(data)//3, 2*len(data)//3, len(data)-1):
            row = data[i]
            checks[(width, row["time"])] = row
    for data in collisions.values():
        for key in ("duration_witness", "successor_witness"):
            for row in data[key] or []:
                checks[(row["width"], row["time"])] = row
    work = work_ledger()
    for row in checks.values():
        state, duration = tuple(row["state"]), 0
        for step in range(row["family_steps"]):
            state, delta = Family(31, 435).step(state, work)
            duration += delta
            assert (section(state) is not None) == (step + 1 == row["family_steps"])
        assert state == tuple(row["next_state"]) and duration == row["duration"]
    pair = collisions["prefix8_summary"]["duration_witness"]
    assert features(pair[0]["state"], 8, True) == features(pair[1]["state"], 8, True)
    width = pair[0]["width"]
    state = (width,) + (0,) * (width - 1)
    check_times = {row["time"]: row for row in pair}
    end = max(check_times)
    for time in range(end + 1):
        if time in check_times:
            assert state[0] >= 17 and not any(state[1:17])
            tail = state[17:]
            for _ in range(15):
                tail = sweep(tail)
            assert (state[0] - 16,) + tail == tuple(check_times[time]["state"])
        if time < end:
            state = sweep(state)
    return {"sampled_and_witness_returns": len(checks), "python_family_work": work,
            "summary_collision_reachability_sweeps": end,
            "summary_collision_normalization_sweeps": 30}


def scores(rows, prediction):
    widths = sorted({r["width"] for r in rows})
    exact = np.array([int(p) == r["offset"] for p, r in zip(prediction, rows)])
    errors = [abs(int(p) - r["offset"]) for p, r in zip(prediction, rows)]
    by_width = [{"width": width, "samples": sum(r["width"] == width for r in rows),
                 "exact_accuracy": float(np.mean([hit for hit, r in zip(exact, rows) if r["width"] == width]))}
                for width in widths]
    return {"samples": len(rows), "exact_accuracy": float(np.mean(exact)),
            "mean_width_accuracy": float(np.mean([r["exact_accuracy"] for r in by_width])),
            "mean_absolute_error_sweeps": float(np.mean(errors)),
            "max_absolute_error_sweeps": max(errors, default=0), "by_width": by_width}


def run(path):
    with open(path) as stream:
        rows, laps = read_dataset(stream)
    split = {name: [r for r in rows if lo <= r["width"] <= hi]
             for name, (lo, hi) in SPLITS.items()}
    if any(not data for data in split.values()):
        raise ValueError("each prespecified split needs at least one completed width")
    counts = Counter(r["width"] for r in split["train"])
    # Each training width has equal total weight; long laps must not silently
    # turn the task into learning one exceptional width.
    sample_weight = np.array([1 / counts[r["width"]] for r in split["train"]])
    y = {name: np.array([r["offset"] for r in data]) for name, data in split.items()}
    learned, collisions = [], {}
    for feature_name, (prefix, summary) in FEATURES.items():
        feature_names = list(features(rows[0]["state"], prefix, summary))
        x = {name: np.array([list(features(r["state"], prefix, summary).values()) for r in data])
             for name, data in split.items()}
        candidates = []
        for depth in (3, 6, 10, None):
            model = DecisionTreeClassifier(max_depth=depth, random_state=0)
            model.fit(x["train"], y["train"], sample_weight=sample_weight)
            validation = scores(split["validation"], model.predict(x["validation"]))
            candidates.append((validation["mean_width_accuracy"], -model.tree_.node_count, model, depth, validation))
        _, _, tree, depth, _ = max(candidates, key=lambda t: t[:2])
        models = [("tree", tree, {"max_depth": depth, "nodes": tree.tree_.node_count})]
        if feature_name in ("prefix8", "prefix8_summary"):
            forest = RandomForestClassifier(n_estimators=64, max_depth=12,
                                            random_state=0, n_jobs=2, max_features="sqrt")
            forest.fit(x["train"], y["train"], sample_weight=sample_weight)
            models.append(("forest", forest, {"trees": 64, "max_depth": 12}))
        for model_name, model, config in models:
            importance = sorted(zip(feature_names, model.feature_importances_), key=lambda p: -p[1])
            learned.append({"features": feature_name, "model": model_name, "config": config,
                            "feature_importances": [(name, float(value)) for name, value in importance[:12]],
                            "scores": {name: scores(data, model.predict(x[name])) for name, data in split.items()},
                            "validation_depth_selection": [{"depth": c[3], "nodes": -c[1],
                                                             "mean_width_accuracy": c[0]} for c in candidates],
                            "tree_first_three_levels": (export_text(tree, feature_names=feature_names, max_depth=3)
                                                        if model_name == "tree" else None)})
        collisions[feature_name] = collision_audit(rows, prefix, summary)
        print(f"finished {feature_name}", flush=True)
    best = max(learned, key=lambda m: m["scores"]["validation"]["mean_width_accuracy"])
    train_labels = set(y["train"].tolist())
    baseline = {name: scores(data, np.full(len(data), 466)) for name, data in split.items()}
    return {"scope": "empirical feature discovery on complete canonical laps; no learned exact algorithm",
            "dataset_sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest(),
            "sklearn_version": sklearn.__version__, "numpy_version": np.__version__,
            "target": "first physical return duration to U0 union U1 minus input F head",
            "split_ranges_inclusive": SPLITS, "lap_metadata": laps,
            "training_width_weights": "equal total weight per width",
            "samples": {name: len(data) for name, data in split.items()},
            "unseen_label_fraction": {name: sum(r["offset"] not in train_labels for r in data) / len(data)
                                      for name, data in split.items()},
            "single_family_step_baseline": baseline,
            "models": learned, "feature_collisions": collisions,
            "independent_validation": independent_validation(rows, collisions),
            "validation_selected_model": {"features": best["features"], "model": best["model"]},
            "physical_sweeps": sum(lap["literal_sweeps"] for lap in laps),
            "tail_normalization_sweeps": sum(lap["normalizing_tail_sweeps"] for lap in laps),
            "limitations": ["unfinished laps excluded; this selects for shorter periods",
                            "test and extrapolation widths are finite evidence only",
                            "feature importances do not identify causal or sufficient variables",
                            "labels required explicit physical orbit enumeration",
                            "duration prediction alone does not supply the successor map or midpoint"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dataset")
    parser.add_argument("output")
    args = parser.parse_args()
    result = run(args.dataset)
    Path(args.output).write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"samples": result["samples"], "selected": result["validation_selected_model"]}))

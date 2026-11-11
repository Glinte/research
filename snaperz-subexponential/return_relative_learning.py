"""A frozen follow-up: relative positions and local motifs, new widths 73--80.

Targets are binary one-F-step returns. These models only guide discovery;
they do not replace any exact transition or verify a counting algorithm.
"""

import argparse
from collections import Counter
import hashlib
from itertools import product
import json
from math import sqrt
from pathlib import Path

from return_learning import features, read_dataset, section


def relative_features(state, motifs=False):
    mode, reduced = section(state)
    n = len(reduced)
    result = {"mode": mode, "head": state[0], "reduced_head": reduced[0]}
    for i in range(8):
        result[f"left_{i}"] = reduced[i] if i < n else -1
        result[f"right_{i}"] = reduced[-i-1] if i < n else -1
    heights, height, contacts = [], 0, []
    for i, value in enumerate(reduced, 1):
        height += value - 1
        heights.append(height)
        if height == 0:
            contacts.append(i)
    result.update({"squares_per_cell": sum(v*v for v in reduced)/n,
                   "contact_density": len(contacts)/n,
                   "first_contact_fraction": contacts[0]/n,
                   "height_max_over_n": max(heights)/n,
                   "height_max_over_sqrt_n": max(heights)/sqrt(n),
                   "height_area_over_n_squared": sum(heights)/(n*n)})
    # Always read all positions. Scaling and endpoints remain meaningful
    # when the input grows beyond every training width.
    for j in range(16):
        start, end = j*n//16, (j+1)*n//16
        block = reduced[start:end]
        result[f"block_{j}_mass_fraction"] = sum(block)/n
        result[f"block_{j}_maximum"] = max(block, default=-1)
        for color in range(3):
            result[f"block_{j}_fraction_{color}"] = block.count(color)/len(block) if block else -1
        result[f"height_at_{j}_over_n"] = heights[min(j*n//16, n-1)]/n
        result[f"height_at_{j}_over_sqrt_n"] = heights[min(j*n//16, n-1)]/sqrt(n)
    if motifs:
        colors = tuple(min(value, 3) for value in reduced)
        for length in (2, 3, 4):
            counts = Counter(colors[i:i+length] for i in range(n-length+1))
            denominator = max(1, n-length+1)
            for word in product(range(4), repeat=length):
                result["motif_" + "".join(map(str, word))] = counts[word]/denominator
    return result


def validate_fresh(rows, laps):
    """Check sampled labels with the independent Python family evaluator."""
    from arithmetic_return_family import Family, work_ledger

    by_width = {}
    for row in rows:
        by_width.setdefault(row["width"], []).append(row)
    work, checked = work_ledger(), 0
    for lap in laps:
        data = by_width[lap["width"]]
        if lap["status"] != "complete":
            assert data[-1]["time"] + data[-1]["duration"] < lap["literal_sweeps"]
        for i in sorted({0, 1, len(data)//2, len(data)-1}):
            row = data[i]
            state, elapsed = row["state"], 0
            for step in range(row["family_steps"]):
                state, duration = Family(31, 435).step(state, work)
                elapsed += duration
                assert (section(state) is not None) == (step + 1 == row["family_steps"])
            assert state == row["next_state"] and elapsed == row["duration"]
            checked += 1
    return {"independently_checked_returns": checked, "python_family_work": work,
            "capped_laps_have_no_artificial_wrap": True}


def validate_feature_domain():
    from snaperz import states

    keys, count = None, 0
    for dimension in range(2, 9):
        for state in states(dimension):
            if section(state) is None:
                continue
            values = relative_features(state, True)
            assert keys is None or tuple(values) == keys
            keys, count = tuple(values), count + 1
            for length in (2, 3, 4):
                total = sum(value for key, value in values.items()
                            if key.startswith("motif_") and len(key) == 6 + length)
                assert abs(total - int(dimension - 1 >= length)) < 1e-12
    return {"catalan_section_states_through_dimension_8": count,
            "same_feature_schema": True, "motif_frequencies_normalized": True}


def run(old_path, fresh_path):
    import numpy as np
    import sklearn
    from sklearn.ensemble import ExtraTreesClassifier
    from sklearn.metrics import accuracy_score, balanced_accuracy_score, roc_auc_score

    with open(old_path) as stream:
        old, _ = read_dataset(stream)
    with open(fresh_path) as stream:
        fresh, laps = read_dataset(stream, include_censored=True)
    train = [row for row in old if row["width"] <= 48]
    validation = [row for row in old if 49 <= row["width"] <= 56]
    if not fresh or any(not 73 <= row["width"] <= 80 for row in fresh):
        raise ValueError("fresh test must use widths 73--80")
    splits = {"train": train, "validation": validation, "fresh_test": fresh}
    y = {name: np.array([r["family_steps"] == 1 for r in rows]) for name, rows in splits.items()}

    def score(rows, target, probability):
        prediction = probability >= 0.5
        by_width = []
        widths = np.array([r["width"] for r in rows])
        for width in sorted(set(widths.tolist())):
            mask = widths == width
            by_width.append({"width": width, "samples": int(sum(mask)),
                             "accuracy": float(accuracy_score(target[mask], prediction[mask])),
                             "roc_auc": float(roc_auc_score(target[mask], probability[mask]))
                             if len(set(target[mask])) == 2 else None})
        return {"samples": len(rows), "accuracy": float(accuracy_score(target, prediction)),
                "balanced_accuracy": float(balanced_accuracy_score(target, prediction)),
                "roc_auc": float(roc_auc_score(target, probability)),
                "mean_width_roc_auc": float(np.mean([v["roc_auc"] for v in by_width if v["roc_auc"] is not None])),
                "majority_baseline": float(max(np.mean(target), 1-np.mean(target))),
                "by_width": by_width}

    results, fitted = [], []
    for name, transform in (("absolute", lambda x: features(x, 64, True)),
                            ("relative", relative_features),
                            ("relative_motifs", lambda x: relative_features(x, True))):
        feature_names = list(transform(train[0]["state"]))

        def matrix(rows):
            output = np.empty((len(rows), len(feature_names)), dtype=np.float32)
            for i, row in enumerate(rows):
                output[i] = list(transform(row["state"]).values())
            return output

        model = ExtraTreesClassifier(n_estimators=96, min_samples_leaf=2, max_depth=None,
                                     random_state=0, n_jobs=2)
        train_matrix = matrix(train)
        model.fit(train_matrix, y["train"])
        val_score = score(validation, y["validation"], model.predict_proba(matrix(validation))[:, 1])
        importance = sorted(zip(feature_names, model.feature_importances_), key=lambda p: -p[1])
        results.append({"features": name, "feature_count": len(feature_names),
                        "feature_importances": [(key, float(value)) for key, value in importance[:20]],
                        "scores": {"train": score(train, y["train"], model.predict_proba(train_matrix)[:, 1]),
                                   "validation": val_score}})
        fitted.append((model, transform, feature_names))
        print(name, "validation AUC", val_score["mean_width_roc_auc"], flush=True)
    selected = max(range(len(results)), key=lambda i: results[i]["scores"]["validation"]["mean_width_roc_auc"])
    # Selection happens before any model is evaluated on the fresh widths.
    for record, (model, transform, names) in zip(results, fitted):
        x = np.empty((len(fresh), len(names)), dtype=np.float32)
        for i, row in enumerate(fresh):
            x[i] = list(transform(row["state"]).values())
        record["scores"]["fresh_test"] = score(fresh, y["fresh_test"], model.predict_proba(x)[:, 1])
        print(record["features"], "fresh accuracy", record["scores"]["fresh_test"]["accuracy"], flush=True)
    return {"scope": "binary return-event prediction; exploratory representation experiment",
            "selection": "mean per-width validation ROC AUC, widths 49--56",
            "selected_features": results[selected]["features"],
            "training_weights": "each return has equal weight, as in the preceding binary diagnostic",
            "model": {"type": "ExtraTreesClassifier", "trees": 96, "min_samples_leaf": 2,
                      "max_depth": None, "random_state": 0},
            "sklearn_version": sklearn.__version__, "numpy_version": np.__version__,
            "old_dataset_sha256": hashlib.sha256(Path(old_path).read_bytes()).hexdigest(),
            "fresh_dataset_sha256": hashlib.sha256(Path(fresh_path).read_bytes()).hexdigest(),
            "fresh_laps": laps, "fresh_physical_sweeps": sum(l["literal_sweeps"] for l in laps),
            "independent_validation": validate_fresh(fresh, laps),
            "feature_domain_check": validate_feature_domain(),
            "results": results,
            "limitations": ["new widths are capped prefixes, not complete cycles",
                            "only completed observed excursions are labeled; no wrap on capped laps",
                            "good prediction alone does not produce a closed return map",
                            "all training labels still require explicit enumeration"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("old_dataset")
    parser.add_argument("fresh_dataset")
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(run(args.old_dataset, args.fresh_dataset), indent=2) + "\n")

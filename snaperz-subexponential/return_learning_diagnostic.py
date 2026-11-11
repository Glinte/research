"""Post-experiment diagnostic, not a new untouched generalization test.

Ask whether the simplest return event can be learned from the entire
residual state, and distinguish width extrapolation from interpolation.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.metrics import accuracy_score, balanced_accuracy_score, roc_auc_score

from return_learning import features, read_dataset


def run(path):
    rows, _ = read_dataset(open(path))
    x = np.array([list(features(r["state"], prefix=56, summaries=True).values()) for r in rows])
    y = np.array([int(r["family_steps"] == 1) for r in rows])
    width = np.array([r["width"] for r in rows])
    configs = {
        "unseen_larger_widths": (width <= 48, width >= 57),
        # This intentionally reuses widths and parts of each orbit. It only
        # diagnoses learnability; it is not evidence of cross-width structure.
        "random_rows_same_widths": (None, None),
    }
    rng = np.random.default_rng(0)
    train_mask = rng.random(len(rows)) < 0.75
    configs["random_rows_same_widths"] = (train_mask, ~train_mask)
    results = {}
    for name, (train, test) in configs.items():
        model = ExtraTreesClassifier(n_estimators=96, max_depth=None, min_samples_leaf=2,
                                     random_state=0, n_jobs=2)
        model.fit(x[train], y[train])
        probability = model.predict_proba(x[test])[:, 1]
        prediction = (probability >= 0.5).astype(int)
        results[name] = {"training_rows": int(sum(train)), "test_rows": int(sum(test)),
                         "train_accuracy": float(model.score(x[train], y[train])),
                         "test_accuracy": float(accuracy_score(y[test], prediction)),
                         "balanced_accuracy": float(balanced_accuracy_score(y[test], prediction)),
                         "roc_auc": float(roc_auc_score(y[test], probability)),
                         "positive_fraction": float(np.mean(y[test])),
                         "majority_baseline": float(max(np.mean(y[test]), 1 - np.mean(y[test])))}
        print(name, results[name], flush=True)
    return {"scope": "post hoc diagnostic; binary one-step return, not exact duration",
            "features": "all 56 available reduced coordinates and state summaries",
            "models": results, "limitations": ["random-row split shares widths and orbits",
                                                "post hoc use of earlier test widths",
                                                "no mathematical impossibility follows from model failure"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dataset")
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(run(args.dataset), indent=2) + "\n")

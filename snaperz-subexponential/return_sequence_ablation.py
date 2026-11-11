"""Post hoc boundary-feature ablation; all test widths have already been used."""

import argparse
import json
from pathlib import Path

import numpy as np
from sklearn.ensemble import ExtraTreesClassifier

from return_learning import features, read_dataset
from return_sequence_learning import score


def run(old_path, test_path):
    with open(old_path) as stream:
        old, _ = read_dataset(stream)
    with open(test_path) as stream:
        test, _ = read_dataset(stream, include_censored=True)
    train = [r for r in old if r["width"] <= 48]
    validation = [r for r in old if 49 <= r["width"] <= 56]
    report = {"scope": "post hoc ablation on already-used test widths; no new holdout",
              "training": "same 30601 returns and uniform weights as frozen pilot", "models": {}}
    for name, keys in (
        ("head_mode", ("dimension", "mode", "head", "reduced_head")),
        ("head_mode_first_contact", ("dimension", "mode", "head", "reduced_head", "first_contact")),
    ):
        def matrix(rows):
            values = [features(r["state"], 0, True) for r in rows]
            return np.array([[f[k] for k in keys] for f in values])

        model = ExtraTreesClassifier(n_estimators=96, min_samples_leaf=2, random_state=0, n_jobs=2)
        model.fit(matrix(train), [int(r["family_steps"] == 1) for r in train])
        report["models"][name] = {
            split: score(rows, model.predict_proba(matrix(rows))[:, 1])
            for split, rows in (("validation", validation), ("test", test))}
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("old_dataset")
    parser.add_argument("test_dataset")
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(run(args.old_dataset, args.test_dataset), indent=2) + "\n")

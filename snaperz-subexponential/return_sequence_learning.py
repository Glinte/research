"""Frozen sequence-learning pilot; predictions guide conjectures, never counts.

Train on complete canonical laps at widths 18--48, select checkpoints on
complete laps at 49--56, then evaluate newly exported prefixes at 81--88.
The latter widths are held out from this experiment, not from all research.
"""

import argparse
from collections import Counter
import copy
import hashlib
import json
from math import log1p
from pathlib import Path
import time

import numpy as np
import sklearn
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.metrics import accuracy_score, roc_auc_score
import torch
from torch import nn
from torch.nn.utils.rnn import pack_padded_sequence

from arithmetic_return_family import Family, work_ledger
from return_learning import features, read_dataset, section


MANIFEST = {
    "train_widths": [18, 48], "validation_widths": [49, 56],
    "test_widths": list(range(81, 89)), "test_sweep_cap_per_width": 1_000_000,
    "training_laps": "complete only", "test_laps": "completed observed excursions",
    "training_weights": "uniform per return for both models",
    "selection": "best epoch per seed by mean per-width validation ROC AUC",
    "seeds": [0, 1, 2], "epochs": 12, "batch_size": 256,
    "optimizer": "Adam", "learning_rate": 0.001, "gradient_norm_cap": 1.0,
    "architecture": "one bidirectional GRU, hidden 32; Linear(68,32), Tanh, Linear(32,1)",
    "token_features": ["log1p(value)", "value/length", "is_zero", "is_one",
                       "is_two", "is_at_least_three", "position/length", "height/length"],
    "metadata": ["mode", "log1p(length)", "log1p(input_head)", "input_head/length"],
    "ensemble": "arithmetic mean of the three selected seed probabilities",
    "baseline": {"trees": 96, "min_samples_leaf": 2, "random_state": 0,
                 "features": "prefix64 and summaries", "n_jobs": 2},
    "probes": "8 evenly spaced rows per validation/test width; one valid adjacent sibling swap",
    "probe_choice": "prefer start >=8; choose candidate by row index modulo candidate count",
    "old_dataset_sha256": "b6745cfaef2c21d4d73b80967f1b70c4707f95cec54c5750fd1f85510f0ee54d",
}


def valid_state(state):
    if not state or any(type(v) is not int or v < 0 for v in state):
        return False
    height = 0
    for v in state:
        height += v - 1
        if height < 0:
            return False
    return height == 0


def tokens(state):
    """State-only, lossless scalar occupancy encoding; no trajectory metadata."""
    if not valid_state(state) or section(state) is None:
        raise ValueError("valid section state required")
    mode, reduced = section(state)
    length, height = len(reduced), 0
    x = []
    for i, value in enumerate(reduced, 1):
        height += value - 1
        x.append([log1p(value), value / length, int(value == 0), int(value == 1),
                  int(value == 2), int(value >= 3), i / length, height / length])
    meta = [mode, log1p(length), log1p(state[0]), state[0] / length]
    return np.asarray(x, dtype=np.float32), np.asarray(meta, dtype=np.float32)


def encode(states):
    encoded = [tokens(tuple(state)) for state in states]
    lengths = torch.tensor([len(x) for x, _ in encoded])
    x = np.zeros((len(states), int(lengths.max()), 8), dtype=np.float32)
    for i, (values, _) in enumerate(encoded):
        x[i, :len(values)] = values
    return (torch.from_numpy(x), lengths,
            torch.from_numpy(np.stack([meta for _, meta in encoded])))


class ReturnGRU(nn.Module):
    def __init__(self):
        super().__init__()
        self.gru = nn.GRU(8, 32, batch_first=True, bidirectional=True)
        self.readout = nn.Sequential(nn.Linear(68, 32), nn.Tanh(), nn.Linear(32, 1))

    def forward(self, x, lengths, meta):
        packed = pack_padded_sequence(x, lengths, batch_first=True, enforce_sorted=False)
        _, hidden = self.gru(packed)
        return self.readout(torch.cat((hidden[0], hidden[1], meta), dim=1)).squeeze(1)


def predict(model, encoded):
    model.eval()
    output = []
    with torch.no_grad():
        for start in range(0, len(encoded[0]), 512):
            output.append(torch.sigmoid(model(*(v[start:start + 512] for v in encoded))).numpy())
    return np.concatenate(output)


def score(rows, probability):
    target = np.array([r["family_steps"] == 1 for r in rows])
    widths = np.array([r["width"] for r in rows])
    by_width = []
    for width in sorted(set(widths.tolist())):
        mask = widths == width
        y, p = target[mask], probability[mask]
        by_width.append({"width": width, "samples": int(mask.sum()),
                         "accuracy": float(accuracy_score(y, p >= 0.5)),
                         "roc_auc": float(roc_auc_score(y, p)) if len(set(y)) == 2 else None,
                         "majority_baseline": float(max(y.mean(), 1 - y.mean()))})

    def averages(items):
        aucs = [v["roc_auc"] for v in items if v["roc_auc"] is not None]
        return {"widths": len(items), "auc_widths": len(aucs),
                "mean_width_auc": float(np.mean(aucs)) if aucs else None,
                "mean_width_accuracy": float(np.mean([v["accuracy"] for v in items])),
                "mean_width_majority_baseline": float(np.mean([v["majority_baseline"] for v in items]))}

    return {"samples": len(rows), "accuracy": float(accuracy_score(target, probability >= 0.5)),
            "majority_baseline": float(max(target.mean(), 1 - target.mean())),
            **averages(by_width), "by_width": by_width,
            "parity": {str(p): averages([r for r in by_width if r["width"] % 2 == p])
                       for p in (0, 1)}}


def sibling_swaps(reduced):
    """Distinct adjacent sibling exchanges in the ordered tree, with offsets."""
    if not valid_state(reduced):
        raise ValueError("Catalan degree sequence required")
    degrees = tuple(reduced) + (0,)
    changes = []

    def visit(start):
        children, end = [], start + 1
        for _ in range(degrees[start]):
            nxt = visit(end)
            children.append((end, nxt))
            end = nxt
        for (a, b), (c, d) in zip(children, children[1:]):
            assert b == c
            if degrees[a:b] != degrees[c:d]:
                changed = degrees[:a] + degrees[c:d] + degrees[a:b] + degrees[d:]
                changes.append((a, changed[:-1]))
        return end

    assert visit(0) == len(degrees)
    return sorted(set(changes))


def from_section(mode, reduced):
    return ((reduced[0] + 1, 0) + tuple(reduced[1:]) if mode == 0
            else (1,) + tuple(reduced))


def probe(models, baseline, rows):
    selected = []
    for width in sorted({r["width"] for r in rows}):
        group = [r for r in rows if r["width"] == width]
        for index in sorted(set(np.linspace(0, len(group) - 1, 8, dtype=int).tolist())):
            row = group[index]
            mode, reduced = section(row["state"])
            candidates = sibling_swaps(reduced)
            candidates = [v for v in candidates if v[0] >= 8] or candidates
            if not candidates:
                continue
            offset, changed = candidates[index % len(candidates)]
            other = from_section(mode, changed)
            assert valid_state(other) and section(other)[0] == mode
            assert Counter(other) == Counter(row["state"])
            selected.append((row, other, offset))
    states = [state for row, other, _ in selected for state in (row["state"], other)]
    encoded = encode(states)
    neural = np.mean([predict(m, encoded) for m in models], axis=0)
    tree = baseline.predict_proba(np.array([list(features(s, 64, True).values()) for s in states]))[:, 1]
    work, records = work_ledger(), []
    for i, (row, other, offset) in enumerate(selected):
        labels, endpoints = [], []
        for state in (row["state"], other):
            after, _ = Family(31, 435).step(state, work)
            endpoints.append(after)
            labels.append(int(section(after) is not None))
        assert labels[0] == int(row["family_steps"] == 1)
        records.append({"width": row["width"], "time": row["time"], "swap_start": offset,
                        "original": row["state"], "perturbed": other,
                        "one_step_endpoints": endpoints, "exact_one_step_labels": labels,
                        "gru_probabilities": neural[2*i:2*i+2].tolist(),
                        "tree_probabilities": tree[2*i:2*i+2].tolist()})
    changed = [r for r in records if len(set(r["exact_one_step_labels"])) == 2]
    agreement = {}
    for name in ("gru", "tree"):
        hits = sum((r[f"{name}_probabilities"][1] - r[f"{name}_probabilities"][0]) *
                   (r["exact_one_step_labels"][1] - r["exact_one_step_labels"][0]) > 0
                   for r in changed)
        agreement[name] = {"direction_correct": hits, "changed_pairs": len(changed)}
    return {"scope": "valid off-orbit perturbations; canonical membership not asserted",
            "pairs": len(records), "label_changing_pairs": len(changed),
            "agreement": agreement, "work": work, "records": records}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(old_path, test_path, checkpoint_dir):
    started = time.monotonic()
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    if sha(old_path) != MANIFEST["old_dataset_sha256"]:
        raise ValueError("unexpected development dataset")
    with open(old_path) as stream:
        old, old_laps = read_dataset(stream)
    train = [r for r in old if 18 <= r["width"] <= 48]
    validation = [r for r in old if 49 <= r["width"] <= 56]
    train_x = encode([r["state"] for r in train])
    val_x = encode([r["state"] for r in validation])
    y = torch.tensor([r["family_steps"] == 1 for r in train], dtype=torch.float32)
    models, histories, checkpoints = [], [], []
    checkpoint_dir = Path(checkpoint_dir)
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    for seed in MANIFEST["seeds"]:
        torch.manual_seed(seed)
        model = ReturnGRU()
        optimizer = torch.optim.Adam(model.parameters(), lr=MANIFEST["learning_rate"])
        history, best, best_state, best_epoch = [], -1, None, None
        for epoch in range(1, MANIFEST["epochs"] + 1):
            model.train()
            order = torch.randperm(len(train))
            total_loss = 0.0
            for ids in order.split(MANIFEST["batch_size"]):
                optimizer.zero_grad()
                logits = model(*(v[ids] for v in train_x))
                loss = nn.functional.binary_cross_entropy_with_logits(logits, y[ids])
                loss.backward()
                nn.utils.clip_grad_norm_(model.parameters(), MANIFEST["gradient_norm_cap"])
                optimizer.step()
                total_loss += float(loss.detach()) * len(ids)
            val = score(validation, predict(model, val_x))
            auc = val["mean_width_auc"]
            history.append({"epoch": epoch, "training_loss": total_loss / len(train),
                            "validation_mean_width_auc": auc})
            if auc > best:
                best, best_epoch, best_state = auc, epoch, copy.deepcopy(model.state_dict())
            print(json.dumps({"seed": seed, **history[-1]}), flush=True)
        model.load_state_dict(best_state)
        path = checkpoint_dir / f"gru-seed-{seed}.pt"
        torch.save(best_state, path)
        checkpoints.append({"seed": seed, "epoch": best_epoch, "sha256": sha(path)})
        histories.append({"seed": seed, "selected_epoch": best_epoch, "history": history,
                          "train": score(train, predict(model, train_x)),
                          "validation": score(validation, predict(model, val_x))})
        models.append(model)
    train_features = np.array([list(features(r["state"], 64, True).values()) for r in train])
    baseline = ExtraTreesClassifier(n_estimators=96, min_samples_leaf=2, random_state=0, n_jobs=2)
    baseline.fit(train_features, y.numpy())
    # The test labels are first read only after every checkpoint is selected.
    with open(test_path) as stream:
        test, laps = read_dataset(stream, include_censored=True)
    if ([r["width"] for r in laps] != MANIFEST["test_widths"] or
            any(r["literal_sweeps"] > MANIFEST["test_sweep_cap_per_width"] for r in laps)):
        raise ValueError("unexpected test widths or simulation budget")
    if any(not any(r["width"] == lap["width"] for r in test) for lap in laps):
        raise ValueError("every test width must supply observed complete excursions")
    test_x = encode([r["state"] for r in test])
    test_probabilities = [predict(m, test_x) for m in models]
    ensemble = np.mean(test_probabilities, axis=0)
    baseline_test = baseline.predict_proba(np.array([list(features(r["state"], 64, True).values()) for r in test]))[:, 1]
    baseline_val = baseline.predict_proba(np.array([list(features(r["state"], 64, True).values()) for r in validation]))[:, 1]
    scores = {"gru_seeds": [score(test, p) for p in test_probabilities],
              "gru_ensemble": score(test, ensemble), "tree_baseline": score(test, baseline_test),
              "tree_validation": score(validation, baseline_val)}
    print(json.dumps({"test": {k: {v: s[v] for v in ("accuracy", "mean_width_auc")}
                               for k, s in scores.items() if isinstance(s, dict)}}), flush=True)
    from return_relative_learning import validate_fresh
    independent = validate_fresh(test, laps)
    probes = probe(models, baseline, validation + test)
    status_scores = {}
    for status in ("complete", "capped"):
        widths = {r["width"] for r in laps if r["status"] == status}
        ids = [i for i, row in enumerate(test) if row["width"] in widths]
        if ids:
            status_scores[status] = {"gru": score([test[i] for i in ids], ensemble[ids]),
                                     "tree": score([test[i] for i in ids], baseline_test[ids])}
    return {"manifest": MANIFEST, "scope": "empirical mechanism discovery; no exact learned counter",
            "versions": {"torch": torch.__version__, "numpy": np.__version__, "sklearn": sklearn.__version__},
            "source_sha256": sha(__file__), "test_dataset_sha256": sha(test_path),
            "parameters_per_gru": sum(p.numel() for p in models[0].parameters()),
            "train_rows": len(train), "validation_rows": len(validation), "test_rows": len(test),
            "test_laps": laps, "new_physical_sweeps": sum(r["literal_sweeps"] for r in laps),
            "new_normalization_sweeps": sum(r["normalizing_tail_sweeps"] for r in laps),
            "reused_development_export_sweeps": sum(r["literal_sweeps"] for r in old_laps),
            "training_histories": histories, "checkpoints": checkpoints,
            "scores": scores, "test_by_lap_status": status_scores,
            "independent_validation": independent, "perturbations": probes,
            "elapsed_seconds": time.monotonic() - started,
            "limitations": ["finite sizes, mostly early orbit prefixes",
                            "validation widths were previously used in research",
                            "aggregate counts for test widths were previously known",
                            "perturbed states are not certified canonical",
                            "prediction and perturbation correlation do not prove a return rule",
                            "simulation-generated labels do not accelerate counting"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("old_dataset")
    parser.add_argument("test_dataset")
    parser.add_argument("output")
    parser.add_argument("--checkpoints", default="/tmp/snaperz-sequence-checkpoints")
    args = parser.parse_args()
    result = run(args.old_dataset, args.test_dataset, args.checkpoints)
    Path(args.output).write_text(json.dumps(result, indent=2) + "\n")

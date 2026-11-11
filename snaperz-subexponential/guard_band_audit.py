"""Independent checks for the band map and constructive tree connectivity."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from guard_band_map import Components, band_count, build_map, cycle_labels
from guard_tree_control import to_star


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def literal(state, work, *, guarded):
    a = list(state)
    prefix = 0
    for i in range(len(a) - 1):
        left, right = a[i], a[i + 1]
        if guarded:
            if left == 1:
                a[i], a[i + 1] = right + 1, 0
            elif left >= 2:
                a[i], a[i + 1] = left - 1, right + 1
        else:
            floor = max(0, i + 1 - prefix)
            a[i] = left - 1 if left > floor else left + right
            a[i + 1] = left + right - a[i]
        prefix += a[i]
    kind = "snaperz" if guarded else "ordinary"
    work[kind + "_sweeps"] += 1
    work[kind + "_gates"] += len(a) - 1
    return tuple(a)


def dyck(state):
    return "".join("1" * a + "0" for a in state)


def rotated(binary):
    height = 0
    for i, bit in enumerate(binary):
        height += 1 if bit == "1" else -1
        if height == 0:
            return binary[1:i] + "1" + binary[i + 1:] + "0"
    raise AssertionError("missing Dyck return")


def replay_control(source, work):
    control = to_star(source)
    state = source
    for action, count in control.operations:
        if action == "rotate":
            for _ in range(count):
                state = literal(state, work, guarded=False)
        else:
            require((action, count) == ("slide", 1), "control instruction")
            left, right = state[-2:]
            require((left, right) in ((0, 1), (1, 0)), "nontrivial final guard")
            require(sum(state[:-2]) >= len(state) - 1, "legal zero in last fibre")
            state = state[:-2] + (1 - left, left)
            work["guard_slides"] += 1
    require(state == (1,) * len(state), "control reaches the star")
    require(control.slides == control.depth_drop, "distance potential")
    work["control_words"] += 1
    work["control_rotations"] += control.rotations
    return dict(width=len(source), rotations=control.rotations, slides=control.slides,
                stored_instructions=len(control.operations))


def audit():
    rows, controls = [], []
    validation, control_work, construction = Counter(), Counter(), Counter()
    for n in range(1, 11):
        model = build_map(n)
        row = model.inventory()
        construction.update(model.work)
        occurrences = 0
        for i, state in enumerate(model.domain):
            actual = literal(state, validation, guarded=True)
            require(model.domain[model.boundary[i]] == actual, "boundary equals Snaperz")
            ordinary = literal(state, validation, guarded=False)
            require(model.domain[model.ordinary[i]] == ordinary, "ordinary base")
            binary = dyck(state)
            require(dyck(ordinary) == rotated(binary), "contour-root rotation")
            occurrences += sum(binary[j:j + 3] == "001" for j in range(len(binary) - 2))
            validation["dyck_states"] += 1
            if n <= 8:
                replay_control(state, control_work)
        require(occurrences == band_count(n), "marked DDU band count")
        vertices, at = cycle_labels(model.ordinary)
        components = Components(len(vertices))
        if model.layers:
            for first, second in model.layers[-1]:
                components.join(at[first], at[second])
        require(components.count == 1, "last guard layer connects all rotation cycles")
        row["last_layer_components"] = components.count
        for layer in model.layers:
            endpoints = [i for pair in layer for i in pair]
            require(len(set(endpoints)) == len(endpoints), "disjoint layer transpositions")
        if n <= 8:
            row["attachment_check"] = model.check_band_attachments()
        root = (n,) + (0,) * (n - 1)
        state, period, visits = root, 0, 0
        while True:
            visits += state[-1]
            state = literal(state, validation, guarded=True)
            period += 1
            if state == root:
                break
            require(period <= len(model.domain), "primitive root cycle closes")
        require((period, visits) == (row["canonical_period"], row["canonical_terminal_visits"]),
                "independent canonical boundary weights")
        rows.append(row)
    for n in (16, 32, 64):
        controls.append(replay_control((n,) + (0,) * (n - 1), control_work))
    directory = Path(__file__).resolve().parent
    files = ("guard_band_map.py", "guard_tree_control.py", "guard_band_audit.py",
             "test_guard_band_map.py", "snaperz.py", "whirling_recognition.py")
    return dict(
        source_sha256={name: hashlib.sha256((directory / name).read_bytes()).hexdigest()
                       for name in files},
        rows=rows, larger_tree_controls=controls, construction_work=dict(construction),
        independent_validation_work=dict(validation), tree_control_work=dict(control_work),
        scope="Explicit finite verification of the all-width proofs; no fast canonical counter.",
        limitations=[
            "The controller selects ordinary rotations and guards independently; it does not iterate A_n.",
            "The band constructor materializes the whole Catalan domain.",
            "The genus bound is for the canonical component, not the length of its canonical boundary.",
            "Implicit guard algebra and selective boundary computations remain open.",
        ],
    )


if __name__ == "__main__":
    report = audit()
    target = Path(__file__).resolve().parent / "results/guard-band-map.json"
    target.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({key: report[key] for key in
                      ("construction_work", "independent_validation_work", "tree_control_work",
                       "larger_tree_controls")}, indent=2))

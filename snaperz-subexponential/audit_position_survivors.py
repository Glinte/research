"""Independently replay exported fifth-gate failures of the native search."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from time import perf_counter

from rotor_position import trace


def audit(path):
    started = perf_counter()
    raw = Path(path).read_bytes()
    seen = set()
    reasons, scratch_prefixes, free_counts = Counter(), Counter(), Counter()
    boxes = 0
    for line in raw.splitlines():
        partial = json.loads(line)
        if (len(partial) != 12 or any(type(v) is not int or not -1 <= v < 9 for v in partial)):
            raise ValueError('invalid partial wiring')
        boxes += 1
        unknown = [i for i, value in enumerate(partial) if value == -1]
        free_counts[len(unknown)] += 1
        for values in product(range(9), repeat=len(unknown)):
            routing = partial.copy()
            for i, value in zip(unknown, values):
                routing[i] = value
            code = sum(v * 9**i for i, v in enumerate(routing))
            if code in seen:
                raise AssertionError('exported subcubes overlap')
            seen.add(code)
            result = trace(tuple(routing))
            if result['failed_boundary'] != 4 or len(result['memories']) != 5:
                raise AssertionError((routing, result))
            reasons[result['reason']] += 1
            scratch_prefixes[''.join(str((m >> 11) & 1) for m in result['memories'])] += 1
    return dict(export_sha256=sha256(raw).hexdigest(), partial_wirings=boxes,
                independent_complete_replays=len(seen),
                all_pass_first_four_gates_and_fail_fifth=True,
                failure_reasons=dict(sorted(reasons.items())),
                scratch_prefixes=dict(sorted(scratch_prefixes.items())),
                partial_wirings_by_unassigned_ports=dict(sorted(free_counts.items())),
                elapsed_seconds=perf_counter() - started)


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('export')
    args = parser.parse_args()
    print(json.dumps(audit(args.export), indent=2))

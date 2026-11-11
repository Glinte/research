"""Pull the proved erasure invariant back to F_(31,435).

All cycle tables and physical erasure trajectories are charged. Labels
propagate around return cycles by the separately proved invariant, not by
a learned classifier. This is a finite domain audit, not a fast counter.
"""

from collections import Counter
import json
from pathlib import Path

from arithmetic_return_family import decode_canonical, work_ledger
from eroding_prefix import ErasureClassifier
from return_cubic_invariants import return_table


def audit(max_width=9):
    classifier = ErasureClassifier(max_states=2000000)
    rows, decoding_work = [], work_ledger()
    for m in range(3, max_width+1):
        inputs, table, construction = return_table(m)
        seen, fibers, cycles, labels = set(), Counter(), Counter(), {}
        witnesses = {}
        for i, state in enumerate(inputs):
            if i in seen:
                continue
            orbit, j = [], i
            while j not in seen:
                seen.add(j)
                orbit.append(j)
                j = table[j]
            physical = decode_canonical(state, 16, decoding_work)
            core, depth = classifier.classify(physical)
            fibers[core] += len(orbit)
            cycles[core] += 1
            for j in orbit:
                labels[j] = core
            witnesses.setdefault(core, {"residual_state": state, "physical_state": physical,
                                        "core_width": core, "return_cycle_length": len(orbit)})
        indices = (range(len(inputs)) if m <= 6 else
                   sorted({i*(len(inputs)-1)//16 for i in range(17)}))
        for i in indices:
            for j in (i, table[i]):
                core, _ = classifier.classify(decode_canonical(inputs[j], 16, decoding_work))
                assert core == labels[i]
        root = inputs.index((m,) + (0,)*(m-1))
        assert labels[root] == 0
        rows.append({"residual_width": m, "physical_width": m+16, "states": len(inputs),
                     "root_fiber_size": fibers[0], "root_fiber_return_cycles": cycles[0],
                     "core_width_fibers": dict(fibers), "core_width_return_cycles": dict(cycles),
                     "representatives": list(witnesses.values()),
                     "direct_return_edges_checked": len(indices),
                     "return_table_work": construction})
    return {"invariant": "eventual erasure width of D_16(x)", "return_family": [31, 435],
            "audit": rows, "physical_erasure_work": classifier.statistics(),
            "decoding_work": decoding_work,
            "limitations": ["full return-domain enumeration and physical trajectory classification",
                            "no subexponential invariant membership algorithm or counter",
                            "finite fiber sizes are not an asymptotic estimate"]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + "\n")

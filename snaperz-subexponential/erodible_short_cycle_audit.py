"""Reproduce complete all-width certificates for supplied small periods."""

import hashlib
import json
from pathlib import Path

from erodible_short_cycles import all_width_certificate
from short_cycle_count import transfer_graph


def audit(max_period=14):
    profiles = []
    for period in range(1, max_period+1):
        profiles.append(all_width_certificate(period))
        transfer_graph.cache_clear()
    here = Path(__file__).resolve().parent
    names = ("erodible_short_cycles.py", "erodible_short_cycle_audit.py",
             "short_cycle_count.py", "eroding_prefix.py", "snaperz.py")
    return {
        "description": "Complete erodible fixed-period counting polynomials, including the empty state",
        "max_period": max_period,
        "profiles": profiles,
        "source_sha256": {name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                          for name in names},
        "limitations": [
            "No claim that every period has finitely many erodible widths",
            "No all-width period-at-least-width theorem",
            "No canonical component selection or subexponential counting bound",
            "The temporal graph is built before the reverse configuration cap applies",
        ],
    }


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("--max-period", type=int, default=14)
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(args.max_period), indent=2)+"\n")

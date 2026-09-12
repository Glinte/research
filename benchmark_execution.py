"""Isolated, resource-bounded measurements of the ordered-word constructor."""

import argparse
import json
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time

from snaperz import reference_count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lengths", type=int, nargs="+",
                        default=[8, 12, 16, 20, 24, 9, 13, 17, 21])
    parser.add_argument("--timeout", type=float, default=10)
    parser.add_argument("--memory-mib", type=int, default=1024)
    parser.add_argument("--save-certificates", action="store_true")
    args = parser.parse_args()
    print(json.dumps({"kind": "environment", "python": platform.python_version(),
                      "platform": platform.platform(), "settings": vars(args)}), flush=True)

    def limit():
        size = args.memory_mib * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (size, size))

    for n in args.lengths:
        command = [sys.executable, "execution_constructor.py", str(n),
                   "--timeout", str(args.timeout)]
        if args.save_certificates:
            command.extend(["--certificate", f"certificates/round42-L{n}.json"])
        started = time.monotonic()
        try:
            proc = subprocess.run(command, cwd=Path(__file__).parent, capture_output=True,
                                  text=True, timeout=args.timeout + 2, preexec_fn=limit)
            if proc.returncode == 0:
                result = json.loads(proc.stdout)
            else:
                result = {"status": "subprocess_error", "stderr": proc.stderr[-1500:]}
        except subprocess.TimeoutExpired:
            result = {"status": "subprocess_timeout"}
        record = {"kind": "case", "length": n, "result": result,
                  "wall_seconds": time.monotonic() - started}
        if result["status"] == "verified":
            # Validation is separate and is not part of the constructor.
            reference = reference_count(n)
            assert all(result[key] == value for key, value in reference.items())
            record["reference"] = reference
        print(json.dumps(record, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()

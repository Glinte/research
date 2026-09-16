"""Bounded subprocess measurements of oracle-built distance certificates."""

import argparse
import json
import platform
import resource
import subprocess
import sys
import time
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lengths", type=int, nargs="+",
                        default=[8, 12, 16, 20, 24, 27, 28, 29, 30, 31, 32, 33, 34, 36, 38, 40])
    parser.add_argument("--orders", nargs="+", default=["forward", "reverse"])
    parser.add_argument("--timeout", type=float, default=40)
    parser.add_argument("--memory-mib", type=int, default=1024)
    parser.add_argument("--max-steps", type=int, default=200000)
    args = parser.parse_args()
    print(json.dumps({"kind": "environment", "python": platform.python_version(),
                      "platform": platform.platform(), "settings": vars(args)}), flush=True)

    def memory_limit():
        limit = args.memory_mib * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))

    for n in args.lengths:
        for order in args.orders:
            start = time.perf_counter()
            try:
                proc = subprocess.run(
                    [sys.executable, "distance_experiment.py", str(n), "--order", order,
                     "--max-steps", str(args.max_steps)], cwd=Path(__file__).parent,
                    capture_output=True, text=True, timeout=args.timeout, preexec_fn=memory_limit)
                stdout, stderr = proc.stdout, proc.stderr
                status = "ok" if proc.returncode == 0 else "error"
            except subprocess.TimeoutExpired as exc:
                stdout, stderr = exc.stdout or b"", exc.stderr or b""
                status = "timeout"
            if isinstance(stdout, bytes):
                stdout = stdout.decode(errors="replace")
            if isinstance(stderr, bytes):
                stderr = stderr.decode(errors="replace")
            records = [json.loads(line) for line in stdout.splitlines() if line.startswith("{")]
            if any(r["stage"] == "orbit_limit" for r in records):
                status = "orbit_limit"
            if status == "ok":
                assert records[-1]["stage"] == "verified" and records[-1]["verified"]
            print(json.dumps({"kind": "case", "n": n, "order": order, "status": status,
                              "wall_seconds": time.perf_counter() - start,
                              "records": records, "stderr_tail": stderr[-1500:]}), flush=True)


if __name__ == "__main__":
    main()

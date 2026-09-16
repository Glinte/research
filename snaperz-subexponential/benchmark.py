"""Run bounded, isolated power-diagram experiments; write JSONL to stdout."""

import argparse
import importlib.metadata
import json
import platform
import resource
import subprocess
import sys
import time
from pathlib import Path

from snaperz import catalan_number, reference_count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--min-n", type=int, default=5)
    parser.add_argument("--max-n", type=int, default=12)
    parser.add_argument("--timeout", type=float, default=30)
    parser.add_argument("--memory-mib", type=int, default=1024)
    parser.add_argument("--orders", nargs="+", default=["coordinate", "reverse", "bitplane"])
    parser.add_argument("--reordering", action="store_true")
    parser.add_argument("--algorithm", choices=["symbolic", "aggregate"], default="symbolic")
    parser.add_argument("--mask-early", action="store_true")
    args = parser.parse_args()
    print(json.dumps({"kind": "environment", "python": platform.python_version(),
                      "platform": platform.platform(), "dd": importlib.metadata.version("dd"),
                      "settings": vars(args)}), flush=True)

    def limit_memory():
        size = args.memory_mib * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (size, size))

    for n in range(args.min_n, args.max_n + 1):
        start = time.perf_counter()
        reference = reference_count(n)
        reference_seconds = time.perf_counter() - start
        for order in args.orders:
            command = [sys.executable, args.algorithm + ".py", str(n), "--order", order]
            if args.reordering:
                command.append("--reordering")
            if args.mask_early:
                command.append("--mask-early")
            start = time.perf_counter()
            try:
                proc = subprocess.run(command, cwd=Path(__file__).parent,
                                      capture_output=True, text=True, timeout=args.timeout,
                                      preexec_fn=limit_memory)
                status = "ok" if proc.returncode == 0 else "error"
                stdout, stderr = proc.stdout, proc.stderr
            except subprocess.TimeoutExpired as exc:
                status = "timeout"
                stdout = exc.stdout or b""
                stderr = exc.stderr or b""
            wall = time.perf_counter() - start
            if isinstance(stdout, bytes):
                stdout = stdout.decode(errors="replace")
            if isinstance(stderr, bytes):
                stderr = stderr.decode(errors="replace")
            records = [json.loads(line) for line in stdout.splitlines() if line.startswith("{")]
            result = next((r for r in records if "period" in r), None)
            if status == "ok":
                assert result is not None
                assert {key: result[key] for key in reference} == reference
            print(json.dumps({"kind": "case", "n": n, "catalan": catalan_number(n),
                              "algorithm": args.algorithm,
                              "mask_early": args.mask_early,
                              "order": order, "reordering": args.reordering, "status": status,
                              "wall_seconds": wall, "reference": reference,
                              "reference_seconds": reference_seconds,
                              "records": records, "stderr_tail": stderr[-1200:]}), flush=True)


if __name__ == "__main__":
    main()

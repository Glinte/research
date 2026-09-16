"""One fixed comparison: linear guards, indexed guards, streaming scalar.

Every trial is a fresh subprocess with the same time and address-space caps.
The method order rotates across repetitions. Timers exclude interpreter/import
startup but include all construction, index updates, and count verification.
"""

import argparse
import json
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time

from execution_constructor import WordConstructor
from scalar_counter import streaming_count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lengths", type=int, nargs="+", default=[16, 24, 32, 40, 25, 41])
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--timeout", type=float, default=5)
    parser.add_argument("--memory-mib", type=int, default=1024)
    parser.add_argument("--max-rules", type=int, default=30000)
    parser.add_argument("--max-build-calls", type=int, default=100000)
    parser.add_argument("--max-guard-checks", type=int, default=5000000)
    parser.add_argument("--max-table-entries", type=int, default=1000000)
    parser.add_argument("--worker", choices=("linear", "indexed", "scalar"))
    parser.add_argument("--length", type=int)
    args = parser.parse_args()
    if args.worker:
        if args.length is None:
            parser.error("--worker requires --length")
        started = time.monotonic()
        if args.worker == "scalar":
            result = streaming_count(args.length, timeout=args.timeout)
        else:
            constructor = WordConstructor(args.length, lookup=args.worker,
                                          max_rules=args.max_rules,
                                          max_build_calls=args.max_build_calls,
                                          max_guard_checks=args.max_guard_checks,
                                          max_table_entries=args.max_table_entries,
                                          timeout=args.timeout)
            result = constructor.run()
        result["method_seconds"] = time.monotonic() - started
        result["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        print(json.dumps(result, sort_keys=True))
        return

    here = Path(__file__).parent
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=here, text=True).strip()
    print(json.dumps({"kind": "environment", "revision": revision,
                      "python": platform.python_version(), "platform": platform.platform(),
                      "settings": vars(args)}), flush=True)

    def limit():
        size = args.memory_mib * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (size, size))

    methods = ("linear", "indexed", "scalar")
    for n in args.lengths:
        expected = None
        for trial in range(args.repeats):
            shift = trial % len(methods)
            for method in methods[shift:] + methods[:shift]:
                command = [sys.executable, "benchmark_guard_lookup.py", "--worker", method,
                           "--length", str(n), "--timeout", str(args.timeout)]
                for option in ("max_rules", "max_build_calls", "max_guard_checks", "max_table_entries"):
                    command.extend(["--" + option.replace("_", "-"), str(getattr(args, option))])
                started = time.monotonic()
                try:
                    process = subprocess.run(command, cwd=here, capture_output=True, text=True,
                                             timeout=args.timeout + 2, preexec_fn=limit)
                    if process.returncode == 0:
                        result = json.loads(process.stdout)
                    else:
                        result = {"status": "subprocess_error", "returncode": process.returncode,
                                  "stderr_tail": process.stderr[-1500:]}
                except subprocess.TimeoutExpired:
                    result = {"status": "subprocess_timeout"}
                if result["status"] == "verified":
                    answer = {key: result[key] for key in ("period", "epsilon", "pulses")}
                    if expected is not None and answer != expected:
                        raise AssertionError(f"count mismatch at length {n}: {answer} != {expected}")
                    expected = answer
                print(json.dumps({"kind": "trial", "length": n, "trial": trial,
                                  "method": method, "result": result,
                                  "wall_seconds": time.monotonic() - started}, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()

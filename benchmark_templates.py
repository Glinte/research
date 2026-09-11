"""Isolated measurements for the extended synthesis and refinement round."""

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
    parser.add_argument("--suite", choices=["invariants", "refinement", "synthesis"], required=True)
    parser.add_argument("--timeout", type=float, default=60)
    parser.add_argument("--memory-mib", type=int, default=1024)
    args = parser.parse_args()
    if args.suite == "invariants":
        cases = [(f"{mode}-{n}", ["synthesis_experiment.py", mode, "--n", str(n)])
                 for n in [4, 8, 12, 16, 20, 24, 28] for mode in ["full", "color"]]
    elif args.suite == "synthesis":
        cases = [(f"certificate-{n}", ["synthesis_experiment.py", "certificate", "--input", path])
                 for n, path in [(14, "certificates/round37-L14.json"), (24, "certificates/round36-L24.json")]]
    else:
        cases = [(f"refine-{n}-{memory}", ["refinement_experiment.py", str(n), "--memory", str(memory)])
                 for n in [4, 6, 8, 10] for memory in [0, 1, 2, 3]]
        cases += [(f"refine-{n}-{memory}", ["refinement_experiment.py", str(n), "--memory", str(memory)])
                  for n, memory in [(8, 4), (8, 5), (10, 7)]]
    print(json.dumps({"kind": "environment", "python": platform.python_version(),
                      "platform": platform.platform(), "settings": vars(args)}), flush=True)

    def memory_limit():
        size = args.memory_mib * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (size, size))

    for name, command in cases:
        start = time.perf_counter()
        try:
            proc = subprocess.run([sys.executable, *command], cwd=Path(__file__).parent,
                                  capture_output=True, text=True, timeout=args.timeout,
                                  preexec_fn=memory_limit)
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
        print(json.dumps({"kind": "case", "name": name, "command": command, "status": status,
                          "wall_seconds": time.perf_counter() - start, "records": records,
                          "stderr_tail": stderr[-1500:]}), flush=True)


if __name__ == "__main__":
    main()

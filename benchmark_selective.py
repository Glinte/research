"""Resource-bounded subprocess measurements for selective refinement."""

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
    parser.add_argument('--suite', choices=['local', 'windows', 'shortlist', 'wide', 'modular'], required=True)
    parser.add_argument('--timeout', type=float, default=120)
    parser.add_argument('--memory-mib', type=int, default=1024)
    args = parser.parse_args()
    if args.suite == 'local':
        cases = [(f'local-{n}-{depth}', ['selective_refinement.py', str(n), '--beam', '1',
                                       '--depth', str(depth), '--max-solves', '3000',
                                       '--max-variables', '824'])
                 for n, depth in [(6, 30), (8, 6), (8, 150)]]
    elif args.suite == 'windows':
        cases = [(f'window-{n}-{budget}', ['window_refinement.py', str(n), '--max-variables', str(budget)])
                 for n, budget in [(6, 400), (8, 400), (10, 600), (10, 1200), (12, 600), (12, 1200)]]
    elif args.suite == 'shortlist':
        cases = [(f'shortlist-{n}', ['window_refinement.py', str(n), '--max-variables', '5000',
                                   '--order', 'shortlist', '--output', f'certificates/round39-L{n}.json'])
                 for n in [6, 8, 10, 12, 14, 16]]
    elif args.suite == 'wide':
        cases = [(f'wide-{n}', ['window_refinement.py', str(n), '--max-variables', str(budget),
                              '--order', 'shortlist', '--output', f'certificates/round39-L{n}.json'])
                 for n, budget in [(14, 15000), (16, 30000)]]
    else:
        cases = [(f'modular-{n}', ['window_refinement.py', str(n), '--max-variables', str(budget),
                                 '--order', 'shortlist', '--modular'])
                 for n, budget in [(12, 5000), (14, 15000), (16, 30000)]]
    print(json.dumps(dict(kind='environment', python=platform.python_version(),
                         platform=platform.platform(), settings=vars(args))), flush=True)

    def limit():
        size = args.memory_mib * 1024 * 1024
        resource.setrlimit(resource.RLIMIT_AS, (size, size))

    for name, command in cases:
        started = time.perf_counter()
        try:
            proc = subprocess.run([sys.executable, *command], cwd=Path(__file__).parent,
                                  capture_output=True, text=True, timeout=args.timeout, preexec_fn=limit)
            stdout, stderr = proc.stdout, proc.stderr
            status = 'ok' if proc.returncode == 0 else 'error'
        except subprocess.TimeoutExpired as exc:
            stdout, stderr = exc.stdout or b'', exc.stderr or b''
            status = 'timeout'
        if isinstance(stdout, bytes):
            stdout = stdout.decode(errors='replace')
        if isinstance(stderr, bytes):
            stderr = stderr.decode(errors='replace')
        records = [json.loads(line) for line in stdout.splitlines() if line.startswith('{')]
        print(json.dumps(dict(kind='case', name=name, command=command, status=status,
                             wall_seconds=time.perf_counter()-started, records=records,
                             stderr_tail=stderr[-1500:])), flush=True)


if __name__ == '__main__':
    main()

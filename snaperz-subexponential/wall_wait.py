"""Finish an exceptional wall wait and replay its checkpoints in parallel."""

import argparse
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from wall_kernels import exceptional_prefix, runs

BLOCK = 1 << 33


def search(engine, x, *, limit=None, parity=False):
    """Run one search. Uncapped returns can use reflection."""
    command = [engine]
    if limit is not None:
        if type(limit) is not int or not 1 <= limit < (1 << 64):
            raise ValueError("the block length must fit in a positive unsigned 64-bit integer")
        command.extend(["--cap", str(limit)])
    if parity:
        command.append("--parity")
    raw = subprocess.check_output(command, input=" ".join(map(str, x))+"\n", text=True)
    return json.loads(raw)


def event(engine, x, limit, parity=False):
    """Search the closed interval of ticks 1 through limit without reflection."""
    if limit is None:
        raise ValueError("a block length is required")
    result = search(engine, x, limit=limit, parity=parity)
    return result["status"], result["steps"], tuple(result["row"])


def trace(engine, h, a, block=BLOCK, parity=False):
    """Emit the exact starting point, intermediate endpoints and first terminal row."""
    _, x = exceptional_prefix(h, a)
    t = 0
    yield t, x
    while True:
        status, steps, x = event(engine, x, block, parity)
        if status == "silent":
            raise ArithmeticError("an exceptional prefix must reach the terminal")
        t += steps
        yield t, x
        if status == "hit":
            return


def last_run(h, a, wait):
    """Translate a first-hit time to the last positive phase at the wall."""
    run = runs(h, a)
    if not run.offset or type(wait) is not int or wait < 1:
        raise ValueError("expected an exceptional case and a positive wait")
    origin = run.entry+a+run.offset-1
    return run._replace(last=origin+wait-1)


def finish(engine, h, a, block=BLOCK, parity=False):
    """Like wall_kernels.complete, using the packed counter for any remaining wait."""
    run = runs(h, a)
    if run.last is not None:
        return run
    wait = 0
    for wait, _ in trace(engine, h, a, block, parity):
        pass
    return last_run(h, a, wait)


def save_points(path, h, a, points):
    """One header and one [elapsed time, row] per line. Flush completed blocks."""
    points = iter(points)
    point = next(points)
    with Path(path).open("w") as f:
        print(json.dumps({"cut": h, "pile": a}), file=f)
        print(json.dumps(point, separators=(",", ":")), file=f, flush=True)
        for point in points:
            print(json.dumps(point, separators=(",", ":")), file=f, flush=True)
    return last_run(h, a, point[0])


def write_trace(path, engine, h, a, block=BLOCK, parity=False):
    return save_points(path, h, a, trace(engine, h, a, block, parity))


def read_trace(path):
    """Check the format, input row and time order without running the engine."""
    with Path(path).open() as f:
        header = json.loads(f.readline())
        h, a = header["cut"], header["pile"]
        rows = [(t, tuple(x)) for t, x in map(json.loads, f)]
    if len(rows) < 2 or rows[0] != (0, exceptional_prefix(h, a)[1]):
        raise ValueError("missing or incorrect start of the search")
    previous = -1
    for t, x in rows:
        if (type(t) is not int or t <= previous or len(x) != h
                or any(type(v) is not int or v < 0 for v in x)):
            raise ValueError("malformed checkpoint")
        previous = t
    return h, a, rows


def check_blocks(rows, engine, jobs=1, parity=True, *, final_hit=True):
    """Check each block independently, optionally requiring a final visit."""
    def replay(i):
        t, x = rows[i-1]
        u, y = rows[i]
        expected = "hit" if final_hit and i == len(rows)-1 else "cap"
        if event(engine, x, u-t, parity) != (expected, u-t, y):
            raise ValueError(f"checkpoint {i} does not match the first-hit scan")

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for _ in pool.map(replay, range(1, len(rows))):
            pass


def check_trace(path, engine, jobs=1, parity=True):
    """Recompute every interval from its supplied start and verify the full chain."""
    h, a, rows = read_trace(path)
    check_blocks(rows, engine, jobs, parity)
    return last_run(h, a, rows[-1][0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("engine", type=Path)
    subs = parser.add_subparsers(dest="action", required=True)
    run = subs.add_parser("run", help="finish the second positive run at a cut")
    run.add_argument("cut", type=int)
    run.add_argument("pile", type=int)
    run.add_argument("--block", type=int, default=BLOCK)
    run.add_argument("--parity", action="store_true")
    run.add_argument("--save", type=Path, help="write checkpoints for an exceptional wait")
    check = subs.add_parser("check", help="replay all blocks using the parity rule")
    check.add_argument("file", type=Path)
    check.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    engine = args.engine.resolve()
    if args.action == "check":
        answer = check_trace(args.file, engine, args.jobs)
    elif args.save:
        answer = write_trace(args.save, engine, args.cut, args.pile, args.block, args.parity)
    else:
        answer = finish(engine, args.cut, args.pile, args.block, args.parity)
    print(json.dumps(answer._asdict()))


if __name__ == "__main__":
    main()

"""Decode positive waits and first ordinary Q bits from unmarked outgoing gaps."""

import argparse
from collections import Counter
from pathlib import Path
from runpy import run_path

reference = run_path(str(Path(__file__).with_name("rank-wait-subsequence.py")))


def read_record(gaps, known, source):
    """The first Q bit is suppressed unless this is a single positive episode."""
    if len(gaps) != len(known) + 1 or (known and not known[-1]):
        raise ValueError("the final episode is positive")
    first = next(source)
    selected = (first == gaps[0] + 1,) + known if known else (True,)
    piece = [first]
    piece.extend(next(source) for _ in range(sum(selected) - 1))
    w = sum(gaps) + len(gaps) - sum(piece)
    if not 0 < w < gaps[-1]:
        raise ValueError("invalid positive wait")
    index = total = 0
    for i, (gap, cut) in enumerate(zip(gaps, selected, strict=True)):
        total += gap + 1
        if cut:
            if i == len(gaps) - 1:
                total -= w
            if total != piece[index]:
                raise ValueError("inconsistent gap")
            index += 1
            total = 0
    return selected, w


def recover(mask, right, stats):
    """Use only the surviving first-hit fields and a cyclic rotation of Z+1."""
    kept = [h for h in reference["hits"](mask) if not h.positive or h.long]
    slots = [h.positive for h in kept]
    if not any(slots):
        stats["no_wait"] += 1
        return [(0, h.long) for h in kept]
    r = [(h.first-kept[i-1].end) % len(mask) for i, h in enumerate(kept)]
    ends = [h.end for h in kept if h.positive]
    # Each outgoing group ends one tick before its sender drops.
    c = reference["hits"](right)
    drops = [h.end+1 for i, h in enumerate(c)
             if i == len(c)-1 or c[i+1].first > h.end+1]
    cut = drops.index(ends[-1])+1
    z = reference["right_gaps"](right)
    assert len(drops) == len(z)
    source = iter(gap+1 for gap in z[cut:]+z[:cut])
    records = reference["blocks"](r, slots)
    # Use reflected W on the ordinary interior. No leading Q bit is supplied.
    mirror = reference["blocks"]([h.long for h in reversed(kept)], slots)
    result = []
    for gaps, back in zip(records, mirror, strict=True):
        known = back[:-2]+(True,) if len(gaps) > 1 else ()
        selected, w = read_record(gaps, known, source)
        stats["positive"] += 1
        stats["optional"] += len(gaps) > 1 and selected[0]
        stats["largest"] = max(stats["largest"], sum(selected))
        stats["selected"] += sum(selected)
        result.extend((0, q) for q in selected[:-1])
        result.append((w, True))
    assert next(source, None) is None
    tail = slots[::-1].index(True)
    return result[tail:]+result[:tail]


def check(n):
    columns = reference["inverse_columns"](n)
    stats = Counter()
    previous = None
    for j in range(1, n+1):
        if j < n:
            mask, truth = reference["inputs"](*columns[j-1:j+2])
        else:
            mask, truth = bytearray(len(columns[0])), []
        if previous is not None:
            incoming, expected = previous
            assert recover(incoming, mask, stats) == expected
        previous = mask, truth
    return n, *(stats[key] for key in FIELDS)


FIELDS = ["positive", "optional", "selected", "largest", "no_wait"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("n", *FIELDS)
    for n in args.widths or range(2, 37):
        print(*check(n), flush=True)

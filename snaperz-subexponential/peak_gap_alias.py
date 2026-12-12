"""Erodible pairs with different primitive periods and the same terminal history."""

from snaperz import sweep
from two_cut import join

# Both have primitive period 26 and positive-time terminal driver 0^7 1^19.
SEEDS = ("31100300130020140010120112012101",
         "14000112111110210301200111130012021101")
# Each letter specifies an active word and an ordinary phase advance.
LOOPS = {
    "a": ("1150000310102111210031001", 14),
    "b": ("11500003101021112100113002120012031001121013001", 16),
    "0": ("115000031010211121001130021200120310011310013001", 16),
    "1": ("115000031010211121001130021200120310011310040001", 15),
    "c": ("11500003101021112100113002120012031001131002200411"
          "00020220031010211121001130021200120310011310040001", 15),
}
TAILS = (
    (("115000031010211121001130021200", 16), ("120230200110", 22)),
    (("111501000", 46), ("14122000010", 22), ("1400200", 25), ("14010012200", 41)),
)
SUFFIXES = {0: (), 4: (("13010", 0),), 8: (("120120210", 0),)}
BRIDGES = (("11210112101300300211110210301200111130012021101", 0),
           ("11210112200220101", 2))
DRIVER = "0"*7 + "1"*19
OBSERVATION = "0"*47 + "11011"


def extend(x, steps):
    """Apply the specified compatible joins to x and choose output phases."""
    for word, advance in steps:
        x = join(x, tuple(map(int, word)))
        for _ in range(advance):
            x = sweep(x)
    return x


def aliases(message="", *, aligned=False, extra=0):
    """Return a pair at width 72 (aligned 212) plus message cost plus extra."""
    if extra not in SUFFIXES:
        raise ValueError("supported extra widths are 0, 4 and 8")
    if aligned:
        seeds, endings = (SEEDS[0],)*2, ("00b", "1c")
    else:
        seeds, endings = SEEDS, ("", "")
    rows = []
    for seed, ending, tail in zip(seeds, endings, TAILS):
        steps = tuple(LOOPS[c] for c in message + ending) + tail + SUFFIXES[extra]
        rows.append(extend(tuple(map(int, seed)), steps))
    return tuple(rows)


def synchronized(message="", *, extra=0):
    """Match the whole erasure-time profile too, at base width 254."""
    from period26_code import Program

    if extra not in SUFFIXES:
        raise ValueError("supported extra widths are 0, 4 and 8")
    first, second = BRIDGES
    recipes = (("cc", (first,) + (LOOPS["a"],)*2), ("", (second,) + (LOOPS["1"],)*4))
    rows = []
    for (ending, steps), tail in zip(recipes, TAILS):
        p = Program.literal(message + ending)
        seed = p.state(21 - p.weight)
        rows.append(extend(seed, steps + tail + SUFFIXES[extra]))
    return tuple(rows)

# Snaperz subexponential counting

Given an extender length `n`, how many 12-game-tick pulses does full
retraction take? We can compute the exact answer. A general algorithm
taking `exp(o(n))` bit operations remains open.

**Start with [the counting results and remaining bounds](counting-results.md).**
The [history counter](support-mirror.md) discovers and checks repeated
stretches independently at each site. At every width it suffices to
bound how well each site's [two collision bits](rank-local-pairs.md)
compress over time. A [second counter](rank-mask-clock.md) predicts
each edge separately and pays for the combinations that are hard
to verify. At even widths, [marking certain collisions](rank-positive.md)
on each edge also suffices. One marking can be replaced by a
[check on one-tick piles](rank-singletons.md).

The [all-width visible counter](rank-flux-visible.md) compares
occupied runs in the two directions of time. Its cost is polynomial
in the width and [two measured quantities](local-history-measure.md#marked-masks-and-retained-gaps-at-every-width).
One counts patterns on individual marked edges. The other counts
patterns in gaps between runs that both discharge multiple times.
[Open strips](rank-gap-strip.md) show how these costs can differ.
The [rank merge theorem](rank-merge.md)
gives another sufficient condition in terms of particle contacts.

[Problem and small examples](review/problem.md) · [Research guide](docs/README.md) · [Notes by topic](docs/topics/README.md)

## Run a counter

Run all project commands from this directory. The [packed period
counter](layer-clock.md) needs a C++17 compiler.

```sh
g++ -O3 -march=native -std=c++17 layer_clock.cpp -o /tmp/snaperz-layers
/tmp/snaperz-layers 50
```

The expected result is

```json
{"n":50,"rows":219911,"done":true,"period":439822,"epsilon":0,"pulses":439773}
```

`period` is the first positive return time of the packed row.
`pulses` is the physical count `(1 + epsilon) * period - n + 1`.
An optional second argument caps the number of packed rows to examine.
A result with `done=false` is a partial search.

For a first visit from an arbitrary Catalan row, use the
[event counter](event-clock.md). For measured pulse counts and their
provenance, see [the pulse table](data/README.md).

## Check a result

The [scalar reference](snaperz.py) and the [standalone review
checker](review/README.md) use the Python standard library. The project
tests use Python 3.12 or newer and the locked `uv` environment.

```sh
uv run --frozen pytest -q test_rank_cover.py
```

Omit the filename to run all discovered tests. Some build C++ programs.
Two [learning experiments](docs/notes/returns/return-learning.md)
require NumPy, scikit-learn and CPU PyTorch. The corresponding test
modules report a skip if these optional packages are missing. Run them
in the learning environment with

```sh
python -m unittest test_invariant_learning test_return_sequence_learning
```

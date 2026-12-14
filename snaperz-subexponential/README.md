# Snaperz subexponential counting

Given an extender length `n`, how many 12-game-tick pulses does full
retraction take? We can compute the exact answer. A general algorithm
taking `exp(o(n))` bit operations remains open.

**Start with [the counting results and remaining bounds](counting-results.md).**
One way to finish the time bound is to divide the row into
[m nearly equal blocks](rank-block-paths.md). For each block,
track its total number of particles at each tick. Count
different stretches of length k in that history, divide by k
and take the maximum over k. It suffices to show that for
every fixed m these m separate scores grow subexponentially
with n. The proof carries the bound from block to block,
starting at the empty prefix. The algorithm works from n alone.

Another option is to study a
[random interval of neighboring sites](rank-block-mass.md).
It suffices to show that for every positive constant c,
the fraction of intervals whose pattern score exceeds
exp(c n) tends to zero. This works at every width, and
the algorithm needs no random samples.

The [history counter](support-mirror.md) discovers and checks repeated
stretches independently at each site. At every width it suffices to
bound how well each site's [two collision bits](rank-local-pairs.md)
compress over time. A [second counter](rank-mask-clock.md) predicts
each edge separately and pays for the combinations that are hard
to verify. Its [nested repetition check](rank-power-clock.md)
allows each edge to repeat groups of runs on independent periods.
At even widths, [marking certain collisions](rank-positive.md)
on each edge also suffices. One marking can be replaced by a
[check on one-tick piles](rank-singletons.md).

For the [all-width visible counter](rank-flux-visible.md) it
suffices to study [one marked collision history per edge](rank-flux-tokens.md).
We can recover silent waits without marking them. Count the
different length-k patterns in each history and divide by k.
The work from n alone is polynomial in n and the largest such
[score D](local-history-measure.md#erasing-silent-waits).
The main question is how fast D can grow on the packed lap.

An [alternative check](rank-product-alignment.md#counting-the-packed-period)
can omit the distinction between one and several discharges
in some cases. Its cost depends on the resulting score E and
how much context is needed to compare nearby repeated schedules.
The smallest scale worked at [all 59 widths tested](rank-product-alignment-census.md)
when the schedule included the episode index modulo four.

The [window counter](rank-product-windows.md) lets different
parts of a copy use different checks. It needs a bound on
[the patterns used for prediction](rank-flux-erasure.md)
and on the [checks that remain difficult](rank-window-delays.md).
We can also [group episodes by their timing](rank-power-windows.md)
and verify repetitions independently in each group.
For prediction it suffices to study a marked collision mask
and the [positive visible wait lengths](rank-wait-positive.md)
separately. A [local test](rank-wait-context.md) can dispense
with even that list. A radius of one passed at all 44
widths sampled. The [prefix code proof](rank-prefix-code.md)
shows why the missing boundaries can be recovered cheaply.
At even widths the collision masks need no marks in this test.

The simpler schedules in this counter passed both checks at
[all 59 sampled widths](rank-product-windows.md#measurements-and-checks)
with the index modulo 16. The growth rates remain open.

The [rank merge theorem](rank-merge.md)
gives another sufficient condition in terms of particle contacts.
We can also [combine the two approaches](rank-clip-clock.md).
The [prefix counter](rank-strip-queries.md) calls the collision
counter on isolated groups of particles. Each call stops at
a deadline or the first time the group reaches a specified site.
The cost bound now needs collision data only on portions of free
gaps, together with the size of the graph of productive prefixes.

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

# A polynomial binary-mass counter for every six-cell state

Every nonnegative six-cell blockless state now has its primitive ordinary
period and complete terminal-one visit count computed in polynomial time
in the bit length of its mass. The algorithm constructs a compact interval
map and sums one marked orbit. It does not iterate the section orbit or
the ordinary orbit, and it is given neither period as an input.

This completes the counting reduction begun with the
[six-cell arithmetic section](six-cell-arithmetic-section.md). The width
is fixed at six. The general canonical problem, with width and mass both
growing, remains open. Random access to arbitrary six-cell times and a
six-cell phase/address solver are not claimed here.

Implementation: [six_interval_counter.py](six_interval_counter.py), using
the [affine interval-orbit counter](affine-interval-orbits.md).

## 1. What is constructed

Normalize an input to a head-one state (1,z) using saturated injection.
The prior entrance theorem handles leading-zero states, two smaller
invariant systems and section cycles with at most twelve returns using
already solved arithmetic routines. All remaining cycles meet

    S={z: at least three of the five tail coordinates are <=5},

outside the two smaller invariant pieces. Their first return has an exact
endpoint, elapsed clock and integer terminal-one count, computed with at
most thirteen explicit head-one transitions and one arithmetic jump.

At fixed mass M, S is a disjoint union of a bounded number of interval
charts and singletons. Exactly two large coordinates give a chart

    z_i=u, z_j=M-1-s-u,       6<=u<=M-7-s,

where s is the sum of the other three coordinates. Choose their positions
and their values in {0,...,5}. Split u into its four residue classes and
write u=4t+r. With at most one large coordinate, mass determines the
state and the chart is a singleton. Remove charts in the two smaller
invariant pieces.

The compiler constructs these charts directly from M, assigns consecutive
rank intervals, and supplies rank/unrank without discovering any orbits.
It then symbolically executes the actual first-return program on each
t interval. Every gate or observation test restricts an interval by an
affine inequality. Its true and false subintervals are computed by integer
division; their points are not enumerated.

## 2. Exact endpoint, clock and readout compilation

Within a literal branch, coordinate expressions have slope 0 or +/-4 in
t. The only unbounded repeat uses q=floor((A-6)/4), which is affine on a
residue chart. Its endpoint, elapsed time and terminal count are inserted
by the proved arithmetic jump formula.

The terminal count on a literal head-one excursion uses at most five
pre-states and its possible late visit at time six. Conditions deciding
those observations are also affine interval tests. Thus both the clock
and the integer terminal-one count are affine on each final source piece.

At the endpoint, split by the exact small-coordinate values and identify
the target chart. A non-singleton source interval maps by

    rank' = rank+c        or        rank' = -rank+c.

The two varying coordinates initially have opposite slopes. Literal
branches do not duplicate them. The arithmetic jump can preserve those
slopes or cancel both; cancellation on a multi-point piece would violate
injectivity of a first return. Singletons are handled separately. The
compiler checks the isometry condition on every piece.

The generated source pieces must partition the entire section rank
interval, and their image intervals must do the same. These conditions
are checked by sorting interval endpoints and testing exact adjacency.
All clock values must be positive and all terminal counts nonnegative
throughout their pieces; checking their two endpoints suffices for affine
functions. These are whole-interval checks, not samples.

## 3. Counting the marked orbit

For each compiled return piece, create the interval pairing between its
source and target. Because the return map is a permutation, the connected
orbit relation of these pairings is exactly its cycle relation. Give each
source rank the affine weight vector

    (elapsed clock, terminal-one count, 1).

Add a singleton marker at the rank reached by the input's normalization
and entrance calculation. The affine interval-pairing algorithm computes
the weight sum of its marked orbit in polynomial binary work. Its three
coordinates are respectively

    (primitive ordinary period, terminal-one visits per period,
     number of arithmetic-section returns).

First-return gaps partition the ordinary cycle, establishing both the
primitive period and the observation count. A preliminary change of phase
does not alter these complete-cycle sums. No midpoint query is needed.

The helper named `reference_counter` is used only on branches already
proved to have a bounded or smaller arithmetic solution. A runtime check
rejects an accidental return to its unbounded section-iteration mode.
Thus the former O(M) loop is not hidden in a fallback.

## 4. Bit complexity and the fixed-width limitation

At fixed width six, the number of chart choices is independent of M.
The return program performs a bounded number of tests and primitive gates
along every branch, including a bounded number of observation-prefix
gates. Consequently its symbolic decision tree has a finite bound
independent of M. The number of compiled interval pieces and affine weight
pieces is therefore uniformly bounded as well. This conclusion follows
from the program and the entrance theorem, not a fitted plateau in the
observed piece counts.

All chart endpoints, ranks, coefficient values and compiled clocks have
O(log(M+2)) bits. The section interval has O(M) points, represented in
binary. The affine orbit algorithm has polynomial dependence on the
description sizes and logarithmic interval length. Including construction,
normalization and readout therefore gives a polynomial in log(M+2).

The default compiler has no empirical piece cap; its proof supplies a
uniform finite bound. An optional caller cap raises if exceeded, producing
no partial counter result. The interval algorithm similarly has a proved
polynomial default ceiling and permits stricter operational caps.

This is the first implemented compact interval-pairing reduction in this
research sequence that counts an unbounded family of Snaperz section
orbits without traversing them. Earlier full-domain ordering obstructions
remain valid: this representation uses a different, induced section at
fixed width. Extending its construction as the width grows is a separate
problem; none of the constants is currently bounded subexponentially in
variable width.

## 5. An independent family with an enormous section orbit

The four-cell prefix (1,1,1,0) has period five and last coordinate zero
at every phase. It therefore evolves independently of an appended positive
two-cell state. For

    x=(1,1,1,0,1,M-4),       m=M-3>=2,

the last pair has period m and exactly one terminal-one visit per pair
lap. Put g=gcd(5,m). The exact complete-cycle values are

    period=5m/g,       terminal visits=5/g,
    arithmetic-section returns=2m/g.

The two head-one prefix phases both belong to S, regardless of the pair
phase, so the last identity counts the actual section used by the compiler.
This supplies an independent large-input test, not a supplied period used
in construction. At M=2^1000+25, the section-return count itself has 1002
bits. The new algorithm computes it without a loop of that length.

## 6. Verification

Five dedicated tests check all compiled points on selected complete small
section shells; every ordinary cycle through mass ten against physical
replay; every piece's endpoints and midpoint on a 1001-bit mass shell;
the independent product formula above; a coupled cycle of period 3657
against literal gates; and input/cap rejection. The compiler checks complete
source and target interval partitions on every construction.

Together with the affine counter, arithmetic-return and five-cell tests,
the current regression command has twenty passing tests:

```sh
python -m unittest test_six_interval_counter test_affine_interval_orbits \
    test_six_cell_returns test_five_cell_dynamics -q
```

The [charged audit](six_interval_audit.py) and its
[saved results](results/six-cell-interval-counter.json) additionally record:

* All 18,564 states and 1,262 ordinary cycles through mass twelve,
  independently replayed in 18,564 sweeps and 92,820 local gates.
* All 43,415 compiled section points across masses 1--12, 24 and 31,
  compared with the separately implemented arithmetic-return program.
* A 1001-bit mass shell, with 13,212 charts, 18,719 return pieces and
  32,226 endpoint/midpoint checks. Compilation uses 809,568 symbolic gate
  nodes and 37,071 return nodes; every branch uses at most twelve explicit
  head-one returns in this control (the proved bound remains thirteen).
* The independent product formula with a 1002-bit section-return count,
  obtained in 32 interval rounds after compilation. A coupled input has
  a 1999-bit ordinary period and uses 86 rounds. Repeating that query from
  its ordinary successor gives the same complete-cycle sums. This last
  check is phase consistency, not an independent replay of the huge period.

Nine source hashes and separate construction, counting and reference-work
ledgers make the audit reproducible:

```sh
python six_interval_audit.py
```

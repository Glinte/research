# Exact lifetime of an even mass projection under an arbitrary tail

Take any Catalan word x of width n. Clip to its first m particles in
width m, with 0<m<n. Suppose the result u is in an alternating even
sector. For example, every positive mass supplied by the
[first parity defect](defect-front.md) works. Other masses can work too.
Define

    L = min { t>0 : project(A_n^t x,m) != A_m^t u },

with infinity for an empty set. All times here count sweeps.

**Theorem.** L can be computed with at most 2m full sweeps, a single
first-passage query on an ordinary m-cell state, and at most m further
m-cell sweeps. The first-passage query returns the first time and state
at which the last particle reaches a given site, or certifies infinity.
The tail beyond particle m+1 may be arbitrary. In particular no tail
trajectory is needed during the long part of the computation.

There is also a limitation. Every finite window of length h in which
the projection agrees contains an independent interval across one
fixed spatial cut of length at least h-2m. An infinite window is an
independent product from time zero. Thus this class of moving mass
cuts can gain only an additive linear extension over the longest
independent interval **inside the window**, even with free discovery.
This does not compare the costs of finding the two decompositions.

## Proof

Use zero-based spatial positions. Let r,j be the positions of particles
m and m+1, numbered from one, g=j-r. As long as the projection agrees,
the last particle on the isolated m-orbit has velocity v in {-1,+1}.
Indeed the terminal occupied index alternates parity between the two
even sectors and changes by at most one. By the
[controlled particle rule](controlled-peak-recursion.md), the next
step disagrees precisely when g=0 and v=+1. In that case the last
retained particle stalls. In all other cases it moves by v. Thus a
stall of that particle detects the first failure without comparing
whole projections.

For g=0 and v=-1, the joined tail follows the pull, so g stays zero.
For g=1 the possibilities are

| v | Situation at j | New gap |
| --- | --- | --- |
| -1 | any | 2 |
| +1 | singleton | 1 |
| +1 | at least two | 0 |

For a fall the first tail site stays put. On a rise the incoming
particle causes a push, advancing the first tail particle only if
it was alone at j. In particular the initial g=1 phase consists of
rises until a turn or a join. It has at most m steps since r lies
between 0 and m-1. From g=0 there are at most m steps up to and
including the first failure, since each earlier step decreases r.

Now suppose g>=2, either initially or after the turn. Until the first
hit of j-1 by the isolated m-orbit, the tail begins at the same j.
Its head stays positive under its own sweep. Before the hit, each full
sweep factors across the fixed cut before j. Indeed the left positions
stay at most j-2, so the gate with the tail sees zero. The first j
cells give exactly the lower state with zero padding removed. Here
j<=m by the Catalan particle bound. If a hit occurs it is a rise from
j-2. The new singleton at j-1 pulls the entire first tail cell, yielding
g=0 with agreement still intact. No later tail information is needed.
The remaining time to failure is the distance to the first rising step
of the lower orbit, including that step. This distance is at most m.

In this last case there were at most m initial steps, one long product
interval and at most m-1 agreeing steps starting with the hit. This
proves the window bound, including intervals ending before a hit. For
infinite agreement a permanent product interval is necessary. Since
the full system is a finite permutation, any property holding on all
sufficiently late rows of a trajectory holds from time zero. An
[inert cut cannot persist](inert-cut-clocks.md) on an erodible state.

## Test on a long wait

At the [width-69 canonical segment](canonical69-shared-wait.md) with
entrance phase 366775 from the all-one state, the first defect supplies
m=68. Its projection first disagrees after 2577 sweeps. The smaller
choice m=42 lasts 71109 sweeps, with the first hit at 71107. This
identifies the exact extent of continuation through the interaction
in that example. The 71106 preceding independent sweeps were already
available from the product argument.

The [reference implementation](native_projection.py) evaluates the
lower first passage literally, stopping at a hit or the return of
the source state. It uses O(n*m + m*P) local operations where P is
the period of the m-cell query source, with O(n) registers of
O(log n) bits plus the O(m)-bit clock. This is a scalar exit query.
For a full endpoint, use the same smaller power and terminal readout
on the tail during the independent portion, then execute the final
at most m interactions literally. The implementation charges the
lower scan via `lower_steps`. Its worst-case bound is exponential.

Run `python -m unittest test_native_projection test_defect_front`.
The exit tests compare against a direct pair of sweeps through width
nine on every admissible mass split, include a permanent split, and
recompute both width-69 lifetimes from the specified entrance.

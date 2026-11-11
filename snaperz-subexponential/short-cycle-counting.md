# Short cycles at growing width

## Outcome and scope

Keep the original Catalan state space: **width L and mass L**, with the exact
Snaperz sweep. Relax only which orbit is counted. Define

\[
F_L(t)=\#\{x:A_L^t x=x\}.
\]

For every fixed temporal period t, `short_cycle_count.py` computes all these
counts through width L in polynomial time in L. Its spatial frontier depends
only on t. No Catalan states or complete trajectories are enumerated.

The first explicit all-width formula is

\[
\boxed{\sum_{L\ge0}F_L(3)z^L=\frac{1-z^2}{1-z-3z^4}.}
\]

Thus F_0(3),...,F_3(3)=(1,1,0,0), and

\[
F_L(3)=F_{L-1}(3)+3F_{L-4}(3),\qquad L\ge4.
\]

Here F_0=1 denotes the formal empty state. For positive widths, the number of
**cycles** of primitive period three has generating function

\[
\boxed{\sum_{L\ge1}c_L(3)z^L=
\frac{z^4(1+z)}{1-z-3z^4}.}
\]

This gives c_L(3)=1,2,2,2,5,11,17 at L=4,...,10 and
F_100(3)=2655094416463776523659. Binary polynomial powering evaluates the
recurrence in O(log L) arithmetic operations on integers with O(L) bits.

**This does not compute the canonical orbit period.** It counts all short
cycles; the canonical orbit is not identified by this global statistic. The
original exp(o(L)) canonical pulse-counting objective remains open.

The [erodible-domain extension](erodible-short-cycles.md) excludes exactly
the spatial returns corresponding to surviving shielded prefixes. It
counts fixed states by erasure-core size and gives complete all-width
erodible counting polynomials for temporal periods one through fourteen.
The dependence on temporal period remains exponential.

## Why the temporal frontier does not grow with width

Write x_i^r for cell i at the start of sweep r, with r modulo t. Let f_i^r
be signed mass transferred across edge i to the right during that sweep.
The exact gate permits f=1 (a forward move), f=0, or f=-b (moving the right
cell's mass b backward). In particular f<=1.

For the prefix mass H_i^r=sum_{j<=i}x_j^r,

\[
f_i^r=H_i^r-H_i^{r+1},\qquad \sum_{r=0}^{t-1}f_i^r=0.
\]

Consequently

\[
\boxed{1-t\le f_i^r\le1.}
\]

This is the useful strengthening over a naive L^{O(t)} space--time transfer:
the flux alphabet is independent of L.

### Occupancy bound

For a nonterminal cell, let a=x_i^r+f_{i-1}^r be its value immediately before
its outgoing gate. If f_i^r=1 then

\[
x_i^{r+1}=x_i^r+f_{i-1}^r-1\le x_i^r.
\]

If f_i^r<=0, the gate has a<=1 and hence

\[
x_i^{r+1}=a-f_i^r\le t.
\]

At least one time has f_i^r<=0, because the fluxes sum to zero. Going around
the time circle therefore proves x_i^r<=t at every time. At the terminal
cell the Catalan prefix condition and total mass L give x_{L-1}^r<=1.
Every coordinate of every counted state is thus at most t.

## Exact spatial transfer

A frontier consists of:

* the incoming t-vector f, with sum zero and entries in [1-t,1];
* a requirement vector e, each entry either unspecified or in {0,...,t-1},
  recording constraints imposed on the next cell by the previous gate.

Choose a temporal occupancy column x=(x^0,...,x^{t-1}) in {0,...,t}^t
satisfying e. Set

\[
a^r=x^r+f^r,\qquad g^r=a^r-x^{r+1}.
\]

The column is legal exactly when all a^r are nonnegative and:

| a^r | Required outgoing flux g^r | Requirement on next cell |
| --- | --- | --- |
| 0 | 0 | unspecified |
| 1 | <=0 | next x^r=-g^r |
| >=2 | 1 | unspecified |

These are the original gate equations, not an approximation. The next
frontier is (g,next requirements). Assign this transition the spatial height
increment x^0-1. A path of L columns is Catalan exactly when all accumulated
heights are nonnegative and the final height is zero.

The initial frontier has zero flux and no requirements. An accepting frontier
has zero flux and only unspecified or zero requirements. This boundary can
be understood by appending a fictitious all-zero cell: at a valid Catalan
terminal cell a<=1, so its extra gate changes nothing and transfers zero.
Conversely acceptance imposes exactly the actual terminal-cell time equation.

Every fixed state determines one transfer path. Conversely every accepting
nonnegative path reconstructs t exact sweeps, with periodic time boundary
and a Catalan initial state. Thus the path count is exactly F_L(t), without
overcounting different descriptions of the same state.

### Cost and the failed enumeration variant

The number of possible frontiers is at most

\[
S(t)\le\binom{2t-1}{t-1}(t+1)^t.
\]

The first implementation enumerated all (t+1)^t occupancy columns per
frontier. It worked at small t, but took about 25 seconds to build t=7.
The replacement generates each column as a local temporal walk:

* a=0 forces the next occupancy to zero;
* a>=2 forces it to a-1;
* only a=1 permits a choice in {1,...,t}.

This closes the same graph exactly and builds t=7 in about 0.01 seconds in
the recorded run. Reachable frontier counts for t=1,...,10 are

\[
2,6,14,30,102,162,562,1662,4055,8776.
\]

For fixed t, the height is between zero and (t-1)L. If E(t) is the number
of weighted transitions, the counting DP takes O(t E(t)L^2) integer
additions and O(t S(t)L) integer storage. The integers have O(L) bits for
fixed t, so the bit complexity is also polynomial in L. The dependence on
t is not controlled well enough to choose t near the canonical period.

## Why the period-three formula is proved

At t=3, adjoining the nonnegative Catalan height to the transfer state still
closes on just 14 reachable states, and the largest height is two. Thus
this particular counting series is rational.

The graph has two accepting states: the initial state and a terminal state
reached by a single column of value one. First-return paths to the initial
state have generating function

\[
R(z)=\frac{3z^4}{1-z}.
\]

To see this directly, discard dead branches. There are three ways to enter
a directed three-cycle, each taking two columns. At every cycle vertex there
is a two-column exit to the initial state. Traversing any k>=0 additional
cycle edges gives exactly three first returns of length k+4. Concatenating
first returns and choosing the optional terminal one-column suffix yields

\[
F(z)=\frac{1+z}{1-R(z)}=\frac{1-z^2}{1-z-3z^4}.
\]

The implementation also provides a separate exact graph-identity check.
For the 14-by-14 adjacency matrix B and accepting indicator a, it verifies

\[
e_0^TB^j(B^4-B^3-3I)a=0,\qquad 0\le j<14.
\]

Cayley--Hamilton implies the identity for every j>=0. This is a finite
certificate for the recurrence, rather than fitting it to observed counts.

## A broader algebraic formulation

For general fixed t, let A_d be the transfer adjacency matrix restricted
to transitions of height increment d in {-1,0,...,t-1}. Let E(z) be the
matrix counting walks which start and end at the same height and never
descend below it. Decomposition at the first step and successive descents
gives the finite polynomial system

\[
E=I+zA_0E+
\sum_{k=1}^{t-1}z^{k+1}A_kE(A_{-1}E)^k.
\]

This is a proper system of formal power series equations after subtracting
the constant matrix I. Its unique formal solution has algebraic entries.
Therefore every fixed-t generating function F(z)=e_0^TE(z)a is algebraic.
This does not mean the polynomial or its degree is small as t grows.
At t=4 the reachable height graph is unbounded. In fact the five-column
word (1,3,1,1,0) takes the initial temporal frontier back to itself while
increasing the Catalan height by one. An all-zero column returns that same
frontier to itself with height increment minus one. Consequently

\[
(1,3,1,1,0)^m0^m,\qquad m\ge1,
\]

is a Catalan state of width and mass 6m, fixed by four sweeps, with unbounded
prefix height as m grows. The temporal-frontier loop is checked exactly in
the tests. Forcing the period-three bounded-height argument onto t=4 would
therefore be incorrect.

## Consequence and limitation for the canonical upper bound

If an independent theorem excludes canonical periods <=B, then all states
on cycles with these periods can be subtracted from the Catalan upper bound:

\[
p_L\le C_L-\sum_{d=1}^B d\,c_L(d).
\]

The API computes c_L(d) by exact divisor subtraction from F_L(d).
However, any fixed B gives only an asymptotically negligible improvement.
The occupancy bound proves

\[
F_L(t)\le[z^L](1+z+\cdots+z^t)^L
\le (4-2^{1-t})^L.
\]

The second inequality evaluates the positive polynomial at z=1/2. Thus
the number of states on cycles <=B is at most B(4-2^{1-B})^L=o(C_L).
Subtracting fixed short cycles provably cannot improve the exponential
base four in that upper bound. A useful extension must let the temporal
cutoff grow, isolate the canonical component, or find a different invariant.

## Validation and reproducibility

`test_short_cycle_count.py` checks the transfer against independent full
cycle decompositions for every L<=10 and every t<=8. It independently
enumerates all temporal columns at t<=5 to check the optimized column
generator, verifies the complete period-three graph identity, and compares
binary powering against the recurrence through width 10,000.

```
.venv/bin/python -m pytest -q test_short_cycle_count.py
.venv/bin/python short_cycle_count.py 3 --max-width 100
```

All 17 tests pass. The audit is in `results/short-cycle-counts.json`.

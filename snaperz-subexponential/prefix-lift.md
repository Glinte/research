# Picking the physical lap in a projected component

The [projected section arcs](prefix-thresholds.md) suffice to
recover the physical lap, including both clocks. For two hidden
cells the rule uses **five possible slots** and three fixed
permutations. At width 19 the whole component has one section
label and 2339 physical rows. The rule separates the three laps
of lengths 936, 935 and 468 and identifies the first as packed.

[Code](prefix_lift.py) · [Tests](test_prefix_lift.py)

## The lift for any hidden length

Keep \(m\ge2\) visible cells, hide d cells and set \(j=m-2\).
At a section the physical state is

\[
        X(v,s)\Vert Z=(v,2+s-\delta(v),0)\Vert Z,\qquad
        \delta(v)=\sum v_i-j .
\]

The slot \((s,Z)\) has \(\delta(v)\le s\le d\), with Z any
[valid suffix](prefix-vertical.md#aggregate-counts) of mass
\(d-s\). Use one projected arc

\[
       (v,s)\longmapsto (w,z,b),\qquad w=\pi_s v,
\]

where z counts zero inputs of the final visible cell and b
counts positive inputs. Put

\[
       e=\delta(w),\qquad q=s-e,\qquad h=b-q.
\]

Then \(q\ge0,\ h\ge1\). Write \(A_k\) for the ordinary closed sweep
on k cells, including the empty identity. Compute

1. \(T=(1,A_d^{z-1} Z)\), a word of length \(d+1\).
2. Repeat q times, sweeping \(T\leftarrow A_{d+1}T\) and then
   adding one to its first cell.
3. Replace T by \(A_{d+1}^h T\).

Writing the result as \(T=(a,Y)\), the next physical section is

\[
                    X(w,e+a-1)\Vert A_d Y .                     \tag{1}
\]

Its clock is \(z+b\). To count terminal ones, include the
initial last cell and the last cell of every sweep output in
steps 1 through 3. The final sweep on Y in (1) is excluded.

### Proof

While the last visible cell is zero the hidden suffix evolves
independently. The first \(z-1\) sweeps keep that cell zero.
On the next sweep it receives a unit, giving T before the last
d gates. From then on the prefix of length \(m-1\) evolves
exactly as in the projected arc until its next pull. Indeed
its swept last pile f sees a positive neighbour. If \(f=0\)
there is no change from the boundary gate. If \(f\ge2\) it
pushes one. Only the pull at \(f=1\) sees the size of the
neighbour, and even then the first j cells are unaffected.

The positive phase starts with mass \(j+1+s\) in the first
\(m-1\) cells and immediately before the pull that mass is
\(j+1+e\). Hence exactly q pushes occur. **Every push precedes
every zero** in this phase. Once f is zero, the next positive
value can only be one, since a sweep brings at most one unit
into an empty last site. This gives the pull. Consequently
there are q single sweeps of T each followed by a new incoming
unit, then h sweeps without any further arrival. They give
exactly the b positive input rows. The pull leaves the last
visible cell zero and makes its predecessor \(1+a\), giving
(1) and the stated terminal count.

Every physical lap in the projected component hits a section.
The last visible site must be active somewhere by
[coverage](prefix-vertical.md#proof). Once it is positive the
preceding covered prefix follows the stopped marker until a
pull, which is exactly a section visit. Thus the cycles of (1)
partition the full laps of the component. This lift also works
with d zero or one by following the actual arcs.

To pick the packed lap start at

\[
                  (v,s,Z)=(U_j,d,0^d).
\]

Here \(U_j\) is the decoding of j ones. This is precisely j
inverse sweeps from the packed root by the
[root suffix identity](erodible-power-rank.md#1-appending-a-root-preserves-the-erasure-core).
Stop at the first return to this entire lifted state. Sum the
durations for the period and use [terminal parity](canonical-membership-counting.md#1-proof-of-the-terminal-section-parity-identity)
for the pulse count.

All local powers can be evaluated by cycling on at most
\(4^{d+1}\) small words. Indeed each length-k tail has mass
at most k, and sweeps preserve its mass. The implementation
uses constant extra words of length \(O(n)\) apart from the
projected arc computation. With \(d=o(n)\) a subexponential
number of physical section visits and subexponential total
arc work would suffice. Neither bound is proved here.

## The five slots for two hidden cells

Name a slot by the three digits \((1+s,A_2 Z)\).
All five are available at surplus \(\delta(v)=0\), only
\(201,210,300\) at surplus one and only 300 at surplus two.
Use cycles

\[
 H=(111\ 120),\quad B=(210\ 300),\quad
 C=(111\ 201\ 120\ 300\ 210).
\]

After following the projected arc to w, apply to the slot,
rightmost first,

\[
             \begin{cases}
               C^h B H^z & e=0,\\
               B^h       & e=1,\\
               \mathrm{Id} & e=2 .
             \end{cases}                                      \tag{2}
\]

Indeed the initial hidden sweeps give \(H^z\) in these
coordinates. The three-cell positive tail at mass one is
fixed. At mass two its sweep interchanges \(110,200\) and
fixes \(101\). Adding a unit to the first coordinate in the
encoding makes this B. At mass three the sweep is C.
An intermediate mass is used once per push, and the final one
for h steps. The extra \(A_2\) in the slot name cancels the
one in (1). Also h depends only on the target w by the
[contraction theorem](terminal-recursion.md), since the terminal
involution preserves exact surplus.

For the width-19 example \(j=15\). All three arcs from \(U_j\)
return there with \(z=31,\ b=436+s\). Formula (2) gives the
cycles \((300\ 111),(120\ 201),(210)\). The packed cycle
starts at 300 and costs \(469+467=936\) sweeps.

### Parity of the number of full laps

Write \(t_2\) for the number of cycles of \(\pi_2\) on the
component labels K. Let \(N_0\) count balanced projected rows
and \(P_1\) count projected rows of excess one with positive
last cell. The number of full laps is congruent to

\[
                         t_2+N_0+P_1\pmod2.                    \tag{3}
\]

Indeed the slot permutation first runs \(\pi_0,\pi_1\) on two
copies each and \(\pi_2\) on one. Its sign at this stage is
\((-1)^{|K|-t_2}\). The extra parity from (2) is
\(\sum_{\delta(v)=0}z_0(v)\) from H, one per balanced label
from B at \(e=0\), and \(\sum_{\delta(w)=1}h(w)\) at \(e=1\).
Here \(z_0(v)\) is the zero count of the surplus-zero arc.
The balanced arcs have positive counts \(h(w)\), and the
surplus-one arcs have positive counts \(h(w)+1-\delta(w)\).
Summing by targets gives exactly \(N_0+P_1\) modulo two.
Every label has odd slot count, so (3) follows from the sign.

Run `python3 -m unittest test_prefix_lift`. Tests compare
the section transitions with individual ordinary sweeps through
width nine and the packed counts at every cut through width 25.

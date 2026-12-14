# Picking the physical lap in a projected component

The [projected section arcs](prefix-thresholds.md) suffice to
recover the physical lap, including both clocks. For two hidden
cells the rule uses **five possible slots** and three fixed
permutations. At width 19 the whole component has one section
label and 2339 physical rows. The rule separates the three laps
of lengths 936, 935 and 468 and identifies the first as packed.
This is the [physical cut rule](wall-cut.md) on phases just
after a pull, expressed using the projected arcs.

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

## Even widths use two permutations of smaller balanced labels

For even \(n\ge4\), take \(m=n-2,\ j=n-4\). Restrict to the
[two even sectors](paired-erasure-clocks.md). In fact the first
m cells then determine the other two. Head parity specifies the
sector. In \(S_1\) the last cell is zero. In \(S_0\) the last
pair must be \(11\) or \(00\), by the good-pair rule and the
terminal bound. The remaining mass determines the pair.

Let W consist of the **erodible staggered** \(S_1\) rows of
width j, using the singleton set of the empty row at \(j=0\).
Define weighted permutations on W,

\[
        L=\pi_0,\qquad U=\operatorname{Ret}_{W}(\pi_2).
\]

Use the positive first return and sum all the arc durations.
Write \(\ell(v),u(v)\) for their respective weights. Then the
cycles of \(LU\) correspond bijectively to **all erodible laps
in the two even sectors at width n**. A cycle F has

\[
  \operatorname{period}(F)=\sum_{v\in F}(u(v)+\ell(Uv)),\qquad
  \operatorname{terminal\ visits}(F)=
             \tfrac12\sum_{v\in F}\ell(Uv).                   \tag{4}
\]

The packed one contains \(U_j\). On this lap (4) recovers the
half-period and visit count of the
[even wall path](wall-even.md#diagonal-path).

### Proof

A physical section cannot be aligned in \(S_0\) because its last
visible pair has the form \((p,0)\) with \(p\ge2\). Hence it
is staggered. Its hidden pair is \(20\) or \(00\) by the
good-pair condition across the visible boundary. Only slots
111 and 300 remain. A balanced label v here ends in zero when
nonempty, since it is a balanced prefix of a staggered row.
It is covered on an erodible lap, hence belongs to W. Conversely
both slots at every member v of W are staggered erodible states.
They append either two copies of \(20\) or the root \(4000\)
to v, using [root extension](erodible-power-rank.md#1-appending-a-root-preserves-the-erasure-core).
The lower map L preserves W since the section in width m at
surplus zero is itself staggered and erodible. The first return
U exists since \(\pi_2\) is a permutation.

On reaching a balanced target, \(h=1\) in (2). Indeed the
involution weight at an empty or zero-ending label is one by
[contraction](terminal-recursion.md#where-the-threshold-one-involution-acts).
In slot 300, formula (2) then gives 111. In slot 111 it forces
z odd and gives 300, since even z would give 201. At every
unbalanced target only 300 is available. Therefore from 300 at
v in W the physical trajectory runs through U to slot 111 at
\(Uv\), then through L back to slot 300.

An upper arc from slot 300 starts with hidden pair \(00\).
If \(e>0\), the positive tail has mass at most two and is
among \(100,200,110\), so there are no terminal visits.
If \(e=0\), the positive tails are \(100,110,111\), giving one
visit. Thus each U return gives one visit. A lower arc starts
with \(20\) and has z odd zero inputs followed by one positive
input with tail \(300\). It contributes
\((z-1)/2=\ell/2-1\) visits. This proves (4). It also proves
that a sector lap avoiding W cannot be erodible, since it would
have no terminal visits despite meeting the section.

### Counting within a component

Take any orbit of the group generated by L and U, of size k.
Suppose L, U and \(LU\) have a, b and f cycles respectively
on this orbit. Each L cycle is an ordinary erodible sector
lap at width \(n-2\). Each U cycle is an excess-two closed
lap at width \(n-2\) meeting W. Summing (4), the total full
period is the sum of all these lower and upper periods, and
twice the total terminal count equals the sum of the lower
periods alone. Also

\[
                  a+b+f\le k+2,\qquad a+b+f\equiv k\pmod2.
\]

Write the cycles of L and U as \(2k-a-b\) transpositions,
using a spanning tree per cycle. The union graph is connected.
Building the product from the identity, at least \(k-1\) steps
join previously disjoint graph components and hence merge
permutation cycles. Every other step merges or splits a cycle,
which gives both assertions.

For example `even_component(20)` has \(k=218\) and one lower and
one upper cycle of lengths 468 and 938. There are two full laps
of lengths 470 and 936 with 73 and 161 terminal visits.
Their total size is 1406, while the
[unrestricted component](prefix-vertical.md) has 6552 rows.
One can compute only the packed cycle by alternating the upper
and lower calls and stopping on return to \(U_j\).

### A parity test using the suffix 4000

For every even \(n\ge4\), let \(r_n\) count the occurrences of
the four final cells \(4000\) on the packed lap. Then

\[
             \epsilon_n = ((p_n/2)\bmod 2)\,(r_n\bmod 2).
                                                               \tag{5}
\]

In fact \(r_n\) is exactly the number of labels in the packed
cycle of \(LU\). Slot 300 at a balanced label is \(v\Vert4000\),
and every occurrence of this suffix has that form.

#### Short proof by terminal runs

Put \(q=p_n/2\), \(x_t=A^{2t}R_n\) and
\(b_t=[x_t\text{ ends in }20]\), indexing t modulo q. The bit
\(b_t\) equals the terminal bit one sweep earlier. Indeed the
last gate must pull a terminal one to enter the staggered
sector, and this pull is the only way to produce 20.

The row \(x_{t+1}\) ends in 4000 exactly when
\((b_t,b_{t+1})=(1,0)\). For \(x_t=y\Vert20\), if \(Ay\)
ends in zero then \(Ax_t=Ay\Vert11\), giving \(b_{t+1}=1\).
Otherwise \(Ay=w\Vert11\) by alignment. The next two rows from
\(x_t\) are \(w\Vert1300\) and \(Aw\Vert4000\) since
nonempty w is aligned and \(Aw\) ends in zero. Conversely
two inverse sweeps from any \(v\Vert4000\) give a suffix 20
by the [root suffix identity](erodible-power-rank.md#1-appending-a-root-preserves-the-erasure-core).
All 4000 rows are staggered.

Thus \(r_n\) counts the runs of ones in \(b_1,\ldots,b_q\).
The word begins and ends in zero and is a palindrome by
[terminal reflection](canonical-membership-counting.md#1-proof-of-the-terminal-section-parity-identity),
since \(b_t=b_{1-t}\). Runs pair except possibly a central
one, whose length has the parity of q. This proves (5) since
the number of terminal visits is the total run length. It
also shows that for each fixed length the number of runs is
even, with at most one exceptional length.

#### Proof on the smaller labels

Write P for the common [terminal involution](terminal-recursion.md)
on the labels. On W it is the contact reflection since
nonempty labels end in zero. It preserves W by the
[paired reversal](erasure-operators.md#the-packed-even-sector).
The two maps

\[
               D=L P,\qquad J=P U
\]

are involutions with symmetric edge lengths \(\ell(Pv)\) and
\(u(v)\), respectively. To see the clock assertion, at level s
the zero count of \(\pi_s\) is symmetric on the involution
\(P\pi_s=E_{j,s} R_{j,s,2}\) by
[threshold reversal](peak-gap-terminal.md#3-a-common-reversal-and-opposite-run).
The positive count on an arc ending at w is
\(s-\delta(w)+\operatorname{weight}_P(w)\), unchanged under
replacing w by \(Pw\). Reversing a sequence of arcs therefore
only trades the two endpoint contributions. Those agree on W,
where this count is \(s+1\). This proves symmetry for both
first returns, using that P preserves W in either direction.
All edge lengths are even since the physical section always
lies in \(S_1\) and each upper or lower return starts and ends
there.

At \(a=U_j\), J fixes a and \(u(a)=2j+4\), a multiple of four.
Indeed at either level \(s=0,2\), the threshold-two lift starts
at \(U_j\Vert(2+s)\), j steps before the packed pile on
\(j+1\) sites. The first threshold-two hit occurs \(j+1\)
steps after that pile. For \(j>0\) the resulting row is
\((s+1,1^{j-1},2)\). The positive phase pushes s times and
pulls on sweeping \(1^{j+1}\), since j is even. Both levels
thus reach the same balanced label in \(2j+2+s\) ticks. At
level zero this label equals \(Pa\), by the
[packed threshold identity](peak-gap-terminal.md#2-terminal-runs-at-width-n)
and \(E_{j,0}O_j=U_j\). Hence level two already returns to W
in one arc. The same identities at \(j=0\) follow directly.

The \(LU=DJ\) cycle of a is the path component of a under
the two matchings. Ignoring loops, start at the J-fixed end
and follow edges of alternating types. The product visits all
vertices, going out along one parity of positions and back
along the other. The second fixed edge is of type D precisely
when the number \(r_n\) of vertices is odd. This also covers
one vertex with two loops.

Sum (4) around this cycle, reindexing the lower terms by J.
The terminal count is the sum of half the D lengths, and the
half-period adds half the J lengths. Every nonloop contributes
twice. If \(r_n\) is even there is no D loop. If \(r_n\) is
odd the only J loop is at a and its half-length is even.
These cases give (5).

The case of a single run is completely classified. Since
\(Ja=a\) and \(La=Pa\), the packed cycle has one label
exactly when \(Da=L^2a=a\). The length of the lower L cycle
of a is the number of terminal visits at width \(n-2\), since
its section consists exactly of the phases ending in 20.
Thus \(r_n=1\) exactly when this lower count is one or two.
The [kernel classification](unimodal-return-kernels.md#7-consequences-for-canonical-histories-and-extension-recursion)
gives precisely

\[
                        n\in\{4,6,10,18\}.
\]

### A smaller period when two packed sections overlap oddly

Write \(\mathcal O_i\) for the packed lap at width i. Set
\(m=n-2,\ q_0=p_m/2\) and define

\[
\begin{aligned}
 \rho &= \#\{v:v\Vert20\in\mathcal O_m,\
                   v\Vert4000\in\mathcal O_n\},\\
 \lambda &= \#\{y\in\mathcal O_m:y\Vert20\in\mathcal O_n\},\\
 c &= [R_m\Vert20\in\mathcal O_n].
\end{aligned}
\]

Then

\[
        \rho\epsilon_n\equiv\lambda
           \equiv (1+q_0)\rho+q_0 c\pmod2.                    \tag{6}
\]

In particular, for odd \(\rho\), a smaller period divisible
by four forces \(\epsilon_n=1\). For a smaller period congruent
to two modulo four, odd \(\rho\) gives \(\epsilon_n=c\).
This still requires an overlap test. Widths 12 and 20 give
examples of the first case, with \(\rho=3,73\) respectively.

To prove (6), let Y be the packed lower cycle of L. It contains
a, so \(\rho=|Y\cap F|\) where F is the packed cycle of \(LU\).
Both cycles are preserved by D. For Y this follows from
\(L=DP\) and the D loop at \(Pa=La\).

Partition the staggered rows of \(\mathcal O_m\) into arcs
from \(w\Vert20\) to \(Lw\Vert20\), excluding the final row.
Each has \(\ell(w)/2\) staggered rows. Appending 20 follows
these rows in order under two sweeps at a time, then reaches
\(Lw\Vert4000\) by the terminal run proof. Thus this entire
arc contributes to \(\lambda\) exactly when \(Lw\in F\).
Putting \(w=Pv\) gives

\[
          \lambda=\sum_{v\in Y\cap F}\ell(Pv)/2 .
\]

Nonloop D terms pair. F has at most one D loop, included in
the sum exactly when \(\rho\) is odd. This proves the first
congruence by (4). On Y the alternating path of D and P has
one D loop at \(Pa\), with half-length \(j+1\) odd. Its arc
starts at \(a\Vert20\) and contains \(R_m\), so this loop
contributes exactly when \(c=1\). There is at most one other
D loop. Its half-length is \(q_0-1\) modulo two since the
sum over Y is \(q_0\). Its inclusion indicator is \(\rho-c\)
modulo two, also valid if it is absent. This proves (6).

Run `python3 -m unittest test_prefix_lift`. Tests compare
the section transitions with individual ordinary sweeps through
width nine and the packed counts at every cut through width 25.
They also check (3) through width ten, (4) on all erodible
sector laps through width twelve, the even component formulas
through width 26 and (5) and (6) through width 32.

### Independent audit

The [inverse sweep audit](prefix_lift_audit.cpp) counts both
suffixes directly on the [binary tape](mass_kernel_tape.py).
The final bit pair 10 detects a terminal one. The final eight
bits 11110000 detect 4000, since the four last cells have total
mass at most four. The implementation uses three 64-bit limbs
and reserves four bits for temporary carries. It iterates once
per ordinary tick. For example, from this directory run

~~~sh
g++ -O3 -std=c++17 prefix_lift_audit.cpp -o /tmp/prefix-lift-audit
/tmp/prefix-lift-audit 94 2800000000
~~~

| n | period | terminal visits | 4000 phases |
|---:|---:|---:|---:|
| 50 | 439822 | 71672 | 8 |
| 66 | 74828050 | 204914 | 26878 |
| 80 | 55206952 | 8750910 | 2923584 |
| 94 | 2723606350 | 383059652 | 127691274 |

At width 94 both suffix counts are even. The pulse formula
therefore gives **2723606257**, 1010 above the supplied
[worksheet value](data/pulse-table.csv#L95). The
[corrected extract](data/pulses-12gt.csv#L95) uses this count. The independent
[layer clock](layer_clock.cpp) also returns half-period
1361803175 and terminal bit zero.

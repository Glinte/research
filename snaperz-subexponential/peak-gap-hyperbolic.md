# An exact hyperbolic return at ordinary width nine

Consider the ordinary sweep \(A\) at width nine and mass
\(m=5L+197\), with \(L\) any positive multiple of 40. The
word
\[
 X_L=(2L+106,0^4,2L+35,6,45,L+5)
\]
has primitive ordinary period
\[
 P_L=17L^2+\frac{13551}{10}L+26820.
\]
It visits terminal occupancy one \(37L/2+675\) times,
and never visits the maximum \(m-8\). The first example
at \(L=40\) has mass 397 and period 108224.

There is an exact **hyperbolic** return near these periodic
words. Integer perturbations grow by the Fibonacci matrix
below. This gives a counterexample to extending translation
acceleration by just waiting for a repeated mode to restore
the labels. It also gives another fast jump by matrix powers.
The family is off the root orbit, as witnessed by the
missing terminal maximum.

## A neighborhood and its measured return

Suppose \(L\ge4000\) is divisible by 40 and
\(1000\max(|a|,|b|)\le L\), with \(a,b\) integers. Put
\[
 X_L(a,b)=(2L+106+40a,0^4,2L+35-40(a+b),6,45,L+5+40b).
\]
On the [kernel section](peak-gap-kernel.md) with
\(K=4,\ d=7,\ q=5\), use the [shifted coordinates](peak-gap-wide.md)
\[
 Y_L(a,b)=(2L+113+40a,L+11+40b,45,6,2L+39-40(a+b)).
\]
Indeed the tail of \(X_L(a,b)\) is swept three times and
reflected. The sweeps move three units from first to last,
then the reflection reverses the positive list and moves
another three from the old first to old last. The head
is reduced by four. The shifts on the new first and last
entries are 11 and 10.

Use the [two-small section](peak-gap-shear.md) \(C_2\) with
\(T=49\) and \(H=2695\). A mode fixes both small positions
and values and all other residues modulo 40. Starting from
\(Y_L(a,b)\), exactly 868 successive first returns to
\(C_2\) give the first positive return to its mode. In
ordinary coordinates the result is
\[
 X_L(a',b'), \qquad
 \begin{pmatrix}a'\\ b'\end{pmatrix}
 =
 U\begin{pmatrix}a\\ b\end{pmatrix},\qquad
 U=\begin{pmatrix}-1&-1\\-1&-2\end{pmatrix}.
\]
The three measurements are
\[
\begin{aligned}
 \text{ordinary duration} &=P_L-(185L+8033)a-(200L+8730)b,\\
 \text{kernel returns} &=68L/5+494-148a-160b,\\
 \text{visits to terminal one} &=37L/2+675-215a-230b .
\end{aligned}
\]
The visit count uses the [shifted clock origin](peak-gap-observe.md)
three ordinary ticks after each endpoint. In fact the
first three ticks from both endpoints have terminal
occupancy strictly above one and below \(m-8\), so the
unshifted counts agree too. No maximum terminal visit
occurs in the measured interval.

## Finite proof on an infinite parameter region

Run `python peak_gap_hyperbolic.py` for the
[certificate](peak_gap_hyperbolic.py). Here is why the
integer checks prove the formulas simultaneously on the
entire stated neighborhood.

For every first return to \(C_2\), the
[odd-width theorem](peak-gap-shear.md) applies as long as
the two small entries stay fixed at the source, each
other entry is at least \(H\) in its specified residue
class, and any simultaneous transfer chooses the same
donor. It gives affine output entries, affine update and
terminal counts, and duration affine at fixed mass. Under
variation in total mass, duration can also have the
product of total mass and an affine term. This follows
directly from the number of full exterior laps times a
lap price determined by total and symbol.

Use the four affinely independent parameter triples
\[
 (4000,0,0),\quad (4040,0,0),\quad (4000,1,0),\quad (4000,0,1).
\]
Proceed by induction over the successive \(C_2\) returns.
If a current entry has values \(v,w,u,t\) in these four
trajectories, its affine function on the region is
\[
 v+(w-v)(L-4000)/40+(u-v)a+(t-v)b .
\]
Equality of all four values proves constancy. Equality
of residues modulo 40 proves the same residue throughout.
For a required lower bound \(D\) put \(c=|u-v|+|t-v|\).
It suffices to check
\[
 1000(v-D)\ge4000c,\qquad 1000(w-v)\ge40c .
\]
The code checks these guards for all three large entries at
every row, including the final output. It requires two
constant small entries, and all large residues fixed.
Consequently the next transfer branch is fixed apart
from the possible simultaneous donor choice.

There are exactly two simultaneous transfers. The first
starts at core index zero, with \((B_2,B_3)=(45,6)\).
The other starts at index 298, with \((B_2,B_3)=(48,6)\).
Both satisfy \(E-B_1\ge40\) by the same affine bounds,
forcing donor two in the theorem. Their two large-vector
maps, **each continued to the next simultaneous transfer**,
are respectively
\[
 (u,v,w)\longmapsto(v+75,w-v-20,u+v-58),
\]
\[
 (u,v,w)\longmapsto(u+v+19,v+3,w-v-19),
\]
where the large vector is read from positions zero, one,
four. Composition gives the asserted matrix and endpoint.
There is no intermediate visit to the starting mode,
since such a visit would start another simultaneous
transfer with small values \(45,6\).

For the measured weights, the only possible monomials
are \(1,L,L^2,a,b,La,Lb\) by the lap price formula.
Adding \((4080,0,0),(4040,1,0),(4040,0,1)\) to the above
probes determines all coefficients by interpolation. The
certificate checks all seven totals and endpoints, using
6076 first returns to \(C_2\). At \(a=b=0\) the first
mode return is the first state return. It is also
primitive in ordinary sweeps since the kernel map is an
actual first return. The remaining 99 axis cases
\(40\le L<4000\) take 85908 first-core queries in total,
stopping at the first state return separately for each.
This proves the claimed axis period and both visit counts
for all positive multiples of 40.

## Repetitions and exact jumps

The matrix \(U\) has eigenvalues \((-3\pm\sqrt5)/2\).
For \(j\ge1\),
\[
 U^j=(-1)^j
 \begin{pmatrix}F_{2j-1}&F_{2j}\\F_{2j}&F_{2j+1}\end{pmatrix}
\]
in the usual Fibonacci sequence \(F_0=0,F_1=1\).
Thus for any \(j\), taking \(L\) large enough, the input
\((a,b)=(1,0)\) undergoes at least \(j\) consecutive
returns to the same mode with nonperiodic displacement.
No positive power of its linear map is a permutation,
and the displacements do not become constant after any
fixed number of passes.

For a proposed count \(j\ge1\), it suffices to check
the source bound at perturbations zero and \(j-1\) in
the sequence of iterates. Each scalar coordinate has
\(3|z_i|\le |z_{i-1}|+|z_{i+1}|\), by the characteristic
polynomial. Hence its maximum absolute value on every
interval is attained at an endpoint. Removing both ends
decreases the maximum by at least a factor \(2/3\).
For a nonzero integer pair this also rules out a valid
length greater than \(4\,\mathrm{bitlength}(L)+2\),
by considering the middle pair. The zero pair admits
arbitrary repetition.

The implementation `jump(L, a, b, j)` uses fast Fibonacci
doubling for the endpoint and
\((I-U)^{-1}(I-U^j)(a,b)^\mathsf{T}\) for the sums of
perturbations in the weights. The guard checks and
the jump take polynomial bit work in the input lengths.
The routine stops at the edge of this certified
neighborhood. It gives no general canonical counting
bound.

Run `python -m unittest peak_gap_hyperbolic_test` for
a literal ordinary cycle, the affine guard certificate,
the jump at a 21-digit parameter and range checks.

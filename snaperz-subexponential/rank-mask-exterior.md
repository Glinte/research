# A common period at both ends of a packed lap

Let x be the inverse packed trajectory of width n and period P
starting at the root. Take \(1\le m\le n/2\). Read the piles
at the two ends together on the ordinary clock,
\[
 A_m(t)=(x_0,\ldots,x_{m-1},x_{n-m},\ldots,x_{n-1})(t).
\]
Write \(R_m\) for the largest integer s such that some **nonwrapping**
interval in \(0,\ldots,P-1\) reads s consecutive copies of one
nonempty word of \(A_m\). The repeated block may be arbitrarily
long. One period must work for all \(2m\) piles simultaneously.

Use ordinary collision masks \(M_i=[x_{i-1}>0][x_i>0]\), with
zero exterior masks, and cyclic factor score E, the largest
number of distinct k-words divided by k. Set
\(D=\max_{0\le h<n}E(M_h,M_{h+1})\).

**Theorem.** Assume
\[
             \mathbb E_{i\ne j}\log E(M_i,M_j)=o(n)             \tag{1}
\]
over distinct internal edges. If \(D\ge 2^{\epsilon n}\) on a
subsequence, there is a constant \(\delta>0\) such that at
every sufficiently large width of this subsequence
\[
                        R_{\lfloor\delta n\rfloor}\ge2^{\delta n}.
                                                                    \tag{2}
\]
Consequently (1) and subexponential \(R_{\lfloor\delta n\rfloor}\)
for arbitrarily small fixed positive \(\delta\) suffice for
deterministic subexponential counting from n alone. A **single**
choice \(m=o(n)\) with subexponential \(R_m\) works too.
The [two-edge counter](rank-local-pairs.md) does not need the
intervals or masks as advice. The required growth bounds remain open.

There is also a sparse version using only ordinary mask pairs
incident to **eight selected edges**, with no comparisons
between two edges in the middle. Below we give quantitative
bounds for that version. This is a different test from
[periods on a single zero clock](rank-mask-powers.md). It
keeps the physical tick count and tests exact equality of the
piles, even when individual masks have very long constant runs.

## A shared observation fixes the relative shifts

Let A be any observation with period P and nonwrapping power
bound R defined as above. If \(Y_1,\ldots,Y_d\) live on the
same clock, then
\[
 E(A,Y_1,\ldots,Y_d)
       \le (2R+3)^{d-1}\prod_{j=1}^d 60E(A,Y_j).              \tag{3}
\]
Indeed fix \(1\le k\le P\). Use the
[pair cover](rank-charge-pairs.md#a-small-cover-of-pair-factors)
on each reading \((A,Y_j)\). There are at most \(60E(A,Y_j)\)
templates with a bin of k possible offsets, each containing the
actual k-word at the indicated offset. Fix all templates and
choose the first offset in k ways. This specifies a k-word of A.
Any two possible offsets in a subsequent template differ by
a period of this word by overlap. At least half the word lies
in one piece without wrapping. Thus a positive such difference
a satisfies \(\lfloor k/(2a)\rfloor\le R\), so there are at
most \(2R+3\) choices per template. This proves (3). Lengths
larger than P have ratio at most one.

## Reversing the observation at the ends

Abbreviate \(A=A_m\) and put \(N_i(t)=M_i(-t)\). Then
\[
                         E(A,N_i)\le(n+1)E(A,M_i).             \tag{4}
\]
The end piles and the total mass n give precisely the needed
prefix masses \(P_j=\sum_{v<j}x_v\) for \(0\le j\le m\) and
\(n-m\le j\le n\). By [rank reflection](rank-clock-waves.md#one-comparison),
\[
                  [P_j(-t)\ge b]=[P_j(t-n+b)\ge b]
                  \qquad(1\le b\le n).
\]
Hence A on \([t-n,t+k)\) determines the reflected A on the
last k ticks, by taking differences of the recovered masses.
Keeping \(M_i\) there too and reversing the result proves (4).

Suppose \(E(A,M_i)\le H\), with \(H\ge1\), on selected edges
including 0 and n. Write g for the largest distance between
consecutive selected edges. Then
\[
         D\le (n+1)(n+2)\binom{n+g}{g}
                  (2R_m+3)^2 (60H)^3(n+1).                   \tag{5}
\]
For \(l\le h<r\) between two consecutive selected edges, use
(3) on \(M_l,N_l,M_r\) and apply (4). These three masks for
\(k+n+1\) ticks and the mass \(P_l\) at the start give the
left flux for k ticks by the
[emission rule](rank-spread-edges.md#the-two-exterior-edges-of-a-strip).
Together with the initial strip row, these data propagate the
strip forward. The target masks are the negative-flux tests
on its edges, including at the boundaries. There are at most
\(n+1\) choices of mass and \(\binom{n+g}{g}\) of row. The
time margin costs a factor of at most \(n+2\), giving (5).

## Eight edges suffice for the comparisons

Take \(m\le w\le n/4\). Choose two disjoint lists
\[
       B_j=\{a_j,b_j-2,b_j-1,b_j\},\qquad
       m\le a_j\le w,\quad n-w\le b_j\le n-m,
\]
each with four distinct internal edges and \(b_j\ge3\).
Require scores at most Q for the sixteen pairs across the
two lists. Select any further internal edges i outside the
lists such that all eight pairs from i to the lists have
score at most Q. Include the two exterior edges. For all
these selected edges we may take
\[
       H=10\binom{n+w}{w}^{\!2}(60Q)^{24}(2Q+1)^8             \tag{6}
\]
in (5), for \(Q\ge1\).

Indeed form a graph on the two lists with all cross edges
and one extra vertex i adjacent to everything, allowing also
the constant exterior reading in this role. Every closed
neighborhood contains i and at least one full list. A list
recovers the end piles with just initial and final data.

* Propagate the prefix \([0,a_j)\) forward from its first
  row with zero incoming flux and right mask \(M_{a_j}\).
* Propagate the suffix \([b_j,n)\) backward from its final
  row with zero outgoing flux and the three masks ending at
  \(b_j\). The [backward rule](rank-mask-bidirectional.md#replaying-a-strip-from-the-right)
  uses two extra ticks on the left and one bit for a partial
  episode. The argument works unchanged with the fixed
  exterior flux at n.

The ambiguity is at most twice the squared binomial in (6).
The [neighborhood bound](rank-mask-bidirectional.md#a-bound-using-neighborhoods-in-a-graph)
with margin two, 24 edges and maximum degree eight gives (6).

## From an average to the two lists

Under (1) there is a threshold \(Q=2^{o(n)}\) exceeded by
only \(o(n^2)\) pairs. Fix any small \(\delta>0\), take
\(m=\lfloor\delta n\rfloor,\ w=2m\), and choose each
\(a_j,b_j\) independently and uniformly in its prescribed
range. The probability of a repeated edge or a bad cross
pair tends to zero. The expected number of further internal
edges failing one of the eight tests is \(o(n)\). Thus we
can choose the two lists so that \(g=o(n)\), counting the
eight list members themselves among the omissions.

Taking base-two logs in (5) and (6) now gives
\[
             \log_2 D\le 2\log_2 R_m+
                  O(\delta\log(2/\delta))n+o(n)
\]
with absolute constant in the O term. Taking \(\delta\)
sufficiently small in terms of \(\epsilon\) proves (2).
For the version with one sublinear m use monotonicity,
since observing more sites can only decrease the exponent.

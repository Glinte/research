# Large collision ratios on an open prefix

How much can the [clock identities](rank-mask-clock.md) themselves
force near the head? Fix \(\eta>0\). Take \(d\ge1\) observed sites
and leave \(s=n-d\ge\eta n\) sites open at the right. For every
sufficiently large n there is a cyclic list X of **distinct Catalan
rows of width n** with the following properties.

* X starts at the packed root. The first d inverse steps and the
  first \(n-1\) ordinary steps from the root are exact on full rows.
* Both the inverse and the ordinary updates are exact on the first
  d sites at every tick, in their respective directions.
* At **every** edge \(1\le j\le d\), including the edge to the open
  part, the reflected support pairs obey the exact emission rule.
  Every occurrence of a particle on one of the first d sites also
  obeys particle retiming.
* On all these edges simultaneously the collision masks satisfy
  \[
                g(M_j)\ \ge\ 4^s\,2^{-O_\eta(\sqrt n)}.       \tag{1}
  \]

Here \(g\) is the maximum of one and the number of different
length-k factors divided by k, without wrapping. Thus even a
prefix covering 99 percent of the sites allows exponential ratios
at the very first edge. For fixed d the exponent in (1) is within
\(O(\sqrt n)\) of the trivial bound from counting all Catalan rows.

The open suffix has no update requirement. This is an obstruction
to using only the listed properties to bound the packed ratios.
It gives no lower bound for genuine packed laps.

For \(d\le(1/2-\eta)n\) we can even impose the
[full-row reflection and several orbit invariants](#imposing-the-full-row-reflection).

## Joining paths of different widths

Write \(X_h\) for the packed inverse lap at width h with period
\(p_h\), extended cyclically. Use the first d piles and the support
at site d, numbering sites from zero. For every \(h>d\) there are
two common values of these observations at times
\[
                  d,\qquad b_h=p_h-h+1.
\]
Call these values L and R, respectively. At time \(t\le d\),
site t carries \(h-t\), the later sites are empty and the earlier
piles are independent of h. This follows inductively from the
[inverse update](local-history.md#1-enough-local-information),
since the earlier piles use only the support of the moving pile.
At \(b_h\) the row is all ones by the ordinary ramp, so
\(b_h\ge h-1\). At both joins the first d piles have total d and
site d is occupied.

For any \(d+2\le m<n\) and any list \(h_1,\ldots,h_a\) with
\(d<h_i<n\), concatenate five paths. Each step increments the
inverse clock by one.

1. Follow \(X_n\) from time zero to d.
2. Traverse one whole lap based at L in each width
   \(h_a,\ldots,h_1\) in that order.
3. Follow \(X_m\) from d to \(b_m\).
4. Traverse one whole lap based at R in each width
   \(h_1,\ldots,h_a\) in that order.
5. Follow \(X_n\) from \(b_n\) to \(p_n\).

The resulting length is \(T=n-m+p_m+2\sum_i p_{h_i}\).
At every step use the first \(d+1\) piles from the **arriving**
row of its source path. Keep the two full width-n ramps including
their endpoints, which agrees with this convention since the R
endpoint is all ones. Elsewhere we can initially pad the source
row with ones. We will choose distinct completions below.

The inverse update on the first d sites only uses the observed
piles and the extra support at departure. The ordinary sweep back
only uses the first \(d+1\) piles at arrival. Both updates
therefore hold even on a change of source width.

## Why reflection survives the joins

Write \(Y(a)=X(-a)\) and \(P_j(t)=\sum_{i<j}X_i(t)\). At a
tick t the reflected edge clock is \(B_j(t)=t+n-P_j(t)\).
The [support pair rule](support-mirror.md#what-one-edge-sees)
requires that the pair on edge j in X emit precisely the pairs in
Y on \([B_j(t),B_j(t+1))\). An 11 emits nothing, 00 and 01 emit
themselves, and 10 emits itself followed by \(X_{j-1}(t)-1\)
copies of 11.

Treat the two outer ramps as one path through the root, so
every path joins at L or R. At a join of inverse time u use the
common ordinary time
\[
                         e(u)=u+n-d-1.
\]
The reflection \(u\mapsto-e(u)\) exchanges the L and R ends of
the outer path, which runs from \(1-n\) to d around zero.
It exchanges each L lap with the corresponding R lap of equal
length, by the reversed ordering. It also exchanges the two ends
of the middle path. Within each source of width h this is exactly
the same pairing, since \(v\mapsto-v-h+d+1\) interchanges d
and \(b_h\) modulo \(p_h\). Hence for every path \([u,v]\) the
observations in Y on \([e(u),e(v)]\) are the reflected observations
of that source, with the time origin translated. All clock
offsets from \(e(u)\) agree with the source because the differences
use only the observed prefix masses.

At a join u the actual clock has
\[
                 1\le B_j(u)-e(u)=d+1-P_j(u)\le d+1-j.
\]
Thus the emission for the path starts inside or after its reflected
path and may run past its end. At offsets \(0\le\tau\le d-j\)
from \(e(v)\) the pair still agrees with continuation in the old
source. At offset zero this is the common observation. For
\(\tau\ge1\), one ordinary sweep gives the support at site j
from the first \(j+1\) input piles, since the incoming value at j
is positive exactly when that output is positive. Each preceding
sweep costs one extra pile. Thus the first \(j+\tau\le d\) piles
at the join suffice. This proves the emissions throughout, even
if a short path puts another join nearby.

For particle retiming suppose rank r lies on site \(i<d\) at
\(u\le t<v\). Its reflected time in Y is \(t+n-r\). Since
\(P_{i+1}\) grows by at most one per tick and starts at most d,
\(r\le d+t-u\). Thus the reflected time is at least \(e(u)+1\).
If it reaches or passes \(e(v)\), its offset is at most \(d-r\).
The full first \(i+1\) piles there are determined by at most
\(i+1+d-r\le d\) piles at the join, since \(r\ge i+1\).
So the reflected rank is still at site i as in the source.
This proves retiming between occurrences in the proposed list.

In particular the [bounds on competing zeros](rank-mask-clock.md#how-many-zeros-compete-with-the-true-match)
hold here as well. The capped prefix evolves deterministically
through a zero run and a collision occurs at the all-one row.
The earlier-zero argument then uses only the emissions and the
Catalan prefix inequalities. The later-zero argument uses the
retimed last particle of the prefix and inverse pile motion up
to its right edge.

## Encoding binary words on all observed edges

Set \(\lambda=\lfloor\sqrt{s}\rfloor\). Choose adjacent widths
\(m,m+1\) between \(d+2\) and \(d+\lambda\) with
\[
              p=p_m,\qquad q=p_{m+1},\qquad
              q/p\le 4^{n/(\lambda-2)}.
\]
Such a pair exists by multiplying all the ratios, using
\(p_{d+\lambda}\le4^n\). Let P and Q be the R laps of these
two widths.

In width h the collision run starting at R on edge j has length
\(h-j\). Indeed the inverse steps from all ones successively
empty the rightmost occupied site and grow the head. No longer
run is possible since every collision increases \(P_j\) by one
and \(j\le P_j\le h\). Consequently the last bit before R is
zero. The word of \(m+1-j\) consecutive ones therefore starts at
the beginning of Q and cannot occur in P or straddle a join
between these laps.

Take \(k=\lfloor 2s-6\sqrt{s}\rfloor\). In step 4 concatenate
one block for every binary word \(a_1\ldots a_k\), of the form
\[
        P\ (Q P^{1+a_1})\ (Q P^{1+a_2})\cdots
               (Q P^{1+a_k})\ Q.
\]
Finish with \(k+2\) more P laps. Sample the collision word on
any observed edge at all p starting offsets inside the first P of
each block. A length \((k+1)(2p+q)\) factor always fits and
includes the entire final Q. The first occurrence of the indicated
run gives the distance to the first Q and hence the starting
offset. Skip its full q ticks, then find the next such run. The
distance after skipping is p or \(2p\), giving the next bit.
Iterate to read all k bits. This works even if the run has other
occurrences inside Q. The resulting ratio is at least
\[
                  \frac{p\,2^k}{(k+1)(2p+q)},
\]
which proves (1).

## Completing the rows without repetition

Reserve the actual two outer ramps. Their rows are distinct since
\(b_n>d\) and the true packed lap has no repetition before return.
Any one prescribed prefix of \(d+1\) piles elsewhere has total w
between \(d+1\) and \(d+\lambda\). In a single narrower lap it
occurs at most \(4^\lambda\) times. Indeed the remaining at most
\(\lambda\) piles carry at most \(\lambda\) units in total, so
there are at most \(\binom{2\lambda}{\lambda}\) possibilities.
This also applies to the middle path. Thus each prefix is needed
at most \(O(k2^k4^\lambda+n)\) times including the outer ramps.

Pad this prefix by zeros to length w and append any Catalan
row of width \(n-w\). These give at least
\(C_{s-\lambda}=4^{s-\lambda}/s^{O(1)}\) choices per prefix.
For large s this exceeds the multiplicity bound. We can assign
the completions injectively, avoiding the reserved rows, with
no changes to any tested identity.

## Imposing the full-row reflection

Suppose \(d\le(1/2-\eta)n\). In addition to the two exact ramps,
both prefix updates, both clock rules, particle occurrences and
distinctness, require the following equality of **full rows**
for the particle reflection D.
\[
                         D X(t)=X(1-n-t).                         \tag{2}
\]
We can still attain simultaneously on \(1\le j\le d\)
\[
                 \log_2 g(M_j)\ge c(n-2d)-O_\eta(\sqrt n).
\]
There are three choices of c, with cumulative requirements.

| c | Additional requirement on every row |
|---|---|
| 2 | Both known prefix colors are zero and the row belongs to the [sixteen-cell suspension](section-prefix-recognizer.md) |
| 1 | The row is also [erodible](eroding-prefix-invariant.md) |
| \(1/2\) | At even n the row is also in the correct [alternating sector](local-score-obstruction.md#1-a-cube-with-exactly-one-canonical-vertex) for its tick |

### Matching whole rows at an offset

Put \(a=d+1,\ b=2a,\ S=n-b,\ \lambda=\lfloor\sqrt S\rfloor\).
First do the construction at cut b in place of d. Use **even**
source widths \(m,m+2\) from \([\max(18,b+2),b+\lambda]\).
Multiplying the consecutive ratios on just these even widths
gives a choice with \(p_{m+2}/p_m\le 2^{O_\eta(\sqrt n)}\).
Use \(k=\lfloor cS-6\sqrt S\rfloor\). The binary construction
still works, since Q begins with \(m+2-j\) collisions and P has
at most \(m-j\) consecutively. Seek the first \(m+1-j\)
consecutive collisions each time.

Call the preliminary list W. We keep its first b piles and both
outer ramps. Complete it so that
\[
        W(1-n+b-t)=C_{b+1}W(t),\qquad C_{b+1}=D_n A_n^b.          \tag{3}
\]
Here \(A_n\) is the ordinary sweep. The outer path through the
root, on \([1-n,b]\), already obeys (3) and is closed under the
time pairing. All the inner paths have even source periods by
sector alternation. Thus \(T-n\) is even. The other ticks, in
\((b,T-n+1)\), pair an even tick t with the odd tick
\(T+1-n+b-t\). Their source times have the same parities as the
ticks, since L occurs at even b and R at odd \(p_h-h+1\).

At each such even t take its actual arriving source row \(x=X_h(r)\)
and append a Catalan tail v of width \(n-h\). Use (3) to obtain the
partner row. By [factorization at a balanced cut](peak-gap-reflect.md#two-words-sharing-one-particle),
\[
 \begin{aligned}
 C_{b+1}(x\Vert v)
      &=A_n^{h-b} C_{h+1}(x\Vert v)\\
      &=A_n^{h-b}\big(X_h(1-r)\Vert D_{n-h}v\big).
 \end{aligned}
\]
The first b piles of this result agree with the first b of
\(X_h(1-r-h+b)\), since \(h-b\) ordinary sweeps cost only
\(h-b\) additional input piles. This is precisely the required
partner on the reflected path, including the common observations
at joins. Equation (3) in the reverse direction follows by
involutivity. Both rows have the root colors and suspension
membership since the two concatenations start with at least
seventeen cells of a packed row and the properties are sweep
invariants.

For \(c=2\) take arbitrary Catalan tails. For \(c=1\) take any
concatenation of roots, which preserves erodibility by
[root appending](erodible-power-rank.md#1-appending-a-root-preserves-the-erasure-core).
Erodibility of the partner follows since both A and D preserve it
by [reverse erasure](reverse-erasure.md#1-reflection-of-an-erasure).

For \(c=1/2\) and even n, append only roots of even widths.
At the even tick the source is staggered, ending in zero. Each
appended even root preserves that sector. At the partner the
displayed concatenation before the final sweeps is aligned.
Indeed \(X_h(1-r)\) is aligned and \(D v\) is aligned. For the
latter, induct on the number of roots. With an initial even root
of width l the same balanced factorization gives
\[
              D(R_l\Vert z)=A^l(X_l(1)\Vert D z).
\]
Aligned words concatenate and the number of sweeps is even.
The partner therefore stays aligned through its \(h-b\) sweeps.

In the three cases there are at least
\(2^{c(S-\lambda)-O(\log n)}\) choices for v, by Catalan
counting or by compositions of \(n-h\) or \((n-h)/2\).
For any one first-b prefix the earlier multiplicity bound is
\(O(k2^k4^\lambda+n)\). This is smaller than the choice count,
so choose distinct even representatives avoiding the reserved
outer path. The partners are then distinct and avoid it too.
An even representative cannot equal an odd partner because their
heads have opposite parities, already forced by the projected
even-width sources.

### Centering the reflection

Finally set
\[
                         X(t)=A_n^a W(t+a).
\]
This preserves distinctness and the stated invariants, with the
correct sector because the time shift and sweep count agree.
Equation (3) and \(D A^a=A^{-a}D\) give (2). The true outer path
is preserved on \([1-n,a]\). At every tick the first a piles
are exactly the original observed ones, since a ordinary steps
use only the first \(2a=b\) piles and agree there with the
preliminary construction on the required shrinking prefix.
These \(d+1\) piles suffice for all the original claims through
edge d, including both update directions and the factor bound.

## Checks

The [scalar checker](rank-clock-head.py) tests 825 lists through
width 13 on 450,547 edge ticks, checking both updates, pair
emissions, rank retiming and the triangular bound. At width 17
it also constructs distinct completions and checks the factor
lower bound for four-bit blocks at each \(1\le d\le6\), with
\(m=d+2\). It checks (2) directly on width 21, 24 and 32
examples, including the alternating sectors at both even widths
and the suspension predicate on the width 32 example.

    python3 rank-clock-head.py

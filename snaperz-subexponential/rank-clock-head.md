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

## Checks

The [scalar checker](rank-clock-head.py) tests 825 lists through
width 13 on 450,547 edge ticks, checking both updates, pair
emissions, rank retiming and the triangular bound. At width 17
it also constructs distinct completions and checks the factor
lower bound for four-bit blocks at each \(1\le d\le6\), with
\(m=d+2\).

    python3 rank-clock-head.py

# Short mass histories from counts of releases

Write \(P_j\) for the mass before cut j in the inverse trajectory
and \(F_j(t)=P_j(t)-P_j(t+1)\) for the flux to the right. Use
\(B=2,d=6\) in general or \(B=3,d=4\) in the
[alternating sectors](support-alphabet.md#two-ticks-at-even-width),
in particular at even packed widths.

**Short histories.** On the packed lap consider each interval I
of \(2n\) ticks separately. Use periodic indexing. Let
\(N_j(I)\) count large releases \(F_j\ge B\), regardless of size.
For every I, suppose we can choose cuts of maximum spacing \(o(n)\),
including the two exterior cuts, so that at every interior chosen
cut \(j\ge4\) the four counts
\[
           N_i(I)+N_i(-I+[-n,0]),\qquad j-3\le i\le j ,
\]
are all \(o(n)\). Here all chosen interior cuts must be at least
four. Both estimates are uniform, but the cuts may change with I.

Then every prefix mass and every spatial interval total has
\(\exp(o(n))\) different cyclic factors of length \(2n+1\),
uniformly over the cuts and intervals. This controls the
[short input A](rank-block-anchor.md) for **every** partition.
Longer factors still need their own estimates. We do not know
if the release condition holds. Below we give a weaker sufficient
condition with several choices of which counts to use.

## Four choices at a time

Work first in any Catalan trajectory, on an arbitrary finite
interval I of k consecutive fluxes. Let \(C_i(I)\) count maximal
runs of \(F_i=-1\) of length at least B within I. Each such run
costs one, regardless of length. These are runs of collisions.
For \(4\le j\le n\) define
\[
 R_j(I)=N_j(I)+
   \min_{\emptyset\ne U\subseteq\{j-3,j-2,j-1\}}
   \left(\sum_{i\in U}C_i(I)+
         \sum_{\substack{j-3\le i<j\\i\notin U}}N_i(I)\right).
\]

**Local theorem.** The word of \(F_j\) on I splits into at most
\(65(1+R_j(I))\) pieces of period d. A word shorter than d qualifies.
The bound is independent of the total mass and the change in
\(P_j\) across I. In particular it allows a large release in a
short interval without the size cost of the
[one-direction drift bound](rank-native-discharges.md).

Fix U. Mark each counted release tick and each counted run.
Cover their union from left to right. At the next uncovered
marked tick take a marking event containing it and keep the rest
of that event as a single interval. Each event can be used at
most once. If it is a run on cut i then \(F_j=-1\) on this
interval except possibly for its last \(j-i\le3\) ticks. Indeed
two successive collisions on cut i force a collision at cut
\(i+1\) on the first tick. Otherwise site i would drop to zero.
Iteration gives the claim. Each marked interval thus takes at
most four pieces.

### An interval without marks

Index four piles by their outgoing cuts \(i=j-3,\ldots,j\),
so the pile for i is \(x_{i-1}\). Give them caps
\[
 c_j=B,\qquad
 c_i=\begin{cases}
  c_{i+1}+1 & i\in U,\\
  B & i\notin U ,
 \end{cases}
 \quad i=j-1,j-2,j-3 .
\]
On the initial part of an unmarked interval where the caps hold,
at most 20 comparisons of \(P_j\) to its value d ticks later
fail, counting only comparisons with both dates in that part.
This follows from the certificate below. Thus at most 41
comparisons of \(F_j\) fail, since each failure needs a mass
failure at this tick or the next, with one extra possibility
at the very end. Starting a new piece at the later tick of each
flux failure gives at most 42 pieces.

At the first cap violation follow an oversized pile. If the
next site is occupied, the pile stays and cannot shrink. If
that site is empty, the pile releases its size minus one.
This is excluded for \(i\notin U\) since it would be a marked
release. Otherwise the transferred pile exceeds \(c_{i+1}\),
so continue following it one site to the right. This path
makes at most three moves. During any interval of stays on cut
i, \(F_i=-1\), so all but at most \(j-i\) of these ticks have
\(F_j=-1\). In the whole remaining interval at most
\(3+2+1+3=9\) ticks can differ from \(-1\), including the
moves. This suffix takes at most 19 pieces. Each unmarked
interval therefore takes at most 61 pieces. There are at most
\(1+R_j(I)\) unmarked intervals for a minimizing U, giving
the stated bound.

### Finite certificate

Use the [four-site graph](rank_native_drift.py) with the caps
above. Vertices carry the four piles and the support of the
next site, together with the phase of the first site plus time
in the alternating case. Use the same pairs and transitions as
in the [drift proof](rank-native-drift.md#proof-by-a-bounded-potential).
In particular to update the four piles allow their left neighbor
to have any size from zero through \(c_{j-3}+1\). A larger value
would exceed the first cap on the next tick if the first pile
is empty. For a positive first pile only support matters, so a
positive left neighbor can always be represented by one,
respecting the required pairing if present.

For each cut in U add a counter of consecutive collisions
including this tick. It is zero at a noncollision, increases
by one on the next collision and must stay below B. On the
initial tick of a path allow any compatible counter. A true
unmarked path can initialize the count from the start of the
unmarked interval.

For every path of d transitions with endpoints u and v let s
be the sum of \(F_j\) over its d departure vertices. The
[certificate](rank_native_mixed.py) constructs a height H
satisfying
\[
                 0\le H\le h,\qquad H(v)-H(u)\ge[s\ne0]
\]
by relaxing these inequalities from zero and verifying all
of them. Read a mask as a binary integer with least significant
bit for \(j-1\), then \(j-2\), then \(j-3\). A set bit means
membership in U.

| B | d | Maximum H for masks 1 through 7 |
|---:|---:|---|
| 2 | 6 | 2, 2, 2, 2, 1, 2, 1 |
| 3 | 4 | 3, 3, 2, 5, 3, 2, 3 |

Telescope in each residue modulo d. There are at most
\(dh\le20\) failed mass comparisons, as used above.

## Counting the short histories

On the packed lap
\[
                   C_i(I)\le1+N_i(-I+[-n,0]).
\]
Indeed a full collision run from tick t of length b means the
[clock](rank-block-reflection.md#columns-between-two-clocks)
\(z_i(t)=t+n-P_i(t)\) takes its value a on exactly \(b+1\)
successive ticks. The first crossing times satisfy
\(T_i(a+1)-T_i(a)=1+F_i(-a)\), so \(F_i(-a)=b\). Distinct
runs give distinct a and \(t\le a\le t+n\). A run already
started before I costs at most one extra. This proves that the
hypothesis at the start implies \(R_j(I)=o(n)\).

In fact assume only that for each I of length \(k=2n\) there is
a grid with maximum spacing \(w=o(n)\) and \(R_j(I)\le r=o(n)\)
at each chosen interior cut, retaining the conventions about
exteriors and the lower bound on j. Put \(Q=65(1+r)\).
Across all such intervals for any fixed chosen cut, the number
of flux words is at most
\[
 D=\sum_{q=1}^{\min(k,Q)}
            \binom{k-1}{q-1}\binom{n+2k+dq}{dq}.
\]
Specify the positive piece lengths. Give up to d values of
\(F_j+1\) per piece, padding by zeros for shorter pieces.
These numbers are nonnegative and their total is at most
\(n+2k\) by telescoping the flux and using \(F_j\ge-1\).
Thus the second binomial suffices. In particular
\(\log D=o(n)\).

For a target cut take its enclosing strip in the chosen grid.
Supply the two cut positions, the initial prefix mass on the
left, the initial piles in the strip and the two flux words.
The [inverse update](local-history.md#1-enough-local-information)
recovers the strip and the target prefix mass on \(k+1\)
consecutive ticks. This gives at most
\[
                     (n+1)^3 \binom{n+w}{w} D^2
\]
different words, proving the result by subtraction of two
prefixes for an interval total. No list of other grid cuts is
needed. The same proof applies to starts with a good grid even
if some starts admit none.

## What an exponential short count would require

Suppose one interval total has at least \(2^{\epsilon n}\)
different cyclic \((2n+1)\)-words for fixed \(\epsilon>0\).
For all sufficiently large n there are constants
\(\delta,\rho>0\) depending only on \(\epsilon\), a band of
\(\lfloor\delta n\rfloor\) consecutive cuts, and at least
\(2^{\rho n}\) disjoint intervals I of length \(2n\) such that
\[
             R_j(I)\ge \rho n
\]
on **every** cut j in the band and **every** one of those I.
This forces many releases of bounded size too. On a common
subset of at least \(\rho n\) cuts, one can arrange that on
each I there are at least \(\rho n\) transfers of one fixed
size \(a\in[B,1/\rho]\) on each of those cuts, using either I
throughout or \(-I+[-n,0]\) throughout. The selected cuts
for transfers can lie up to three cuts left of the band.

For the proof first take \(w=\lfloor\delta_0 n\rfloor\),
\(r=\lfloor\rho_0 n\rfloor\) with both constants sufficiently
small and positive. The square of the preceding bound is less
than \(2^{\epsilon n/2}\) by
\(\log\binom{n+u}{u}=O(u\log(2+n/u))\) for \(1\le u\le n\).
Thus at least \(2^{\epsilon n-1}\) starts have no such grid.
Taking all eligible cuts leaves a gap longer than w at every
such start. Dropping indices below four if necessary and
pigeonholing the gap location gives a common band of length
\(\lfloor\delta_0 n/2\rfloor\), losing only a polynomial
factor. We may choose starts greedily so that even the unions
of each I with its reflected enlargement are disjoint across
different starts. Each choice excludes only \(O(n)\) starts.

Now use a smaller left portion of this band of length
\(\lfloor\delta n\rfloor\). For each j in it, taking all
three left cuts in U and applying the reflection bound forces
at least \(\rho_0 n/5\) large releases on some cut in
\([j-3,j]\), on I or its reflected enlargement. The sum of
positive fluxes there is at most \(4n\), since the longer
window has length \(3n\). Hence for some fixed
\(M=\lceil 40/\rho_0\rceil\) at least \(\rho_0 n/10\) of
the transfers have sizes in \([B,M]\). Choose one size with
at least \(\rho_0 n/(10M)\) occurrences. Pigeonhole the
choices of displacement, direction and size simultaneously
for the whole smaller band, costing at most
\((8M)^{\delta n}\). Choose \(\delta\) sufficiently small
after fixing M. Finally keep a common direction and size
on a positive fraction of the band, removing duplicated
transfer cuts at cost at most four. Reducing \(\rho\) gives
both conclusions.

The [tests](test_rank_native_mixed.py) check all fourteen
certificates and compare paths and oversized tails against
the packed laps through width 14. They also verify the
reflection of collision runs through width 18.

    python3 rank_native_mixed.py
    python3 -m unittest test_rank_native_mixed test_rank_native_drift

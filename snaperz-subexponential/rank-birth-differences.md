# Two comparisons of positive births at distant sites

On the packed lap with period p write \(B_i(t)=(b-h)_+\)
when transition t gives site i a birth of size h with b
subsequent left collisions. Use zero off births. Set
\(\bar B_i(t)=B_i(-1-t)\) with inverse time zero at the root.

For distinct receiving sites i and j, count factors in these
**separate** words:
\[
                  B_i-B_j,\qquad B_i-\bar B_j .                 \tag{1}
\]
For each word W let \(g(W)\) be the largest number of distinct
nonwrapping k-factors divided by k over all positive k, with
minimum one. Let \(D_{ij}\) be the larger score in (1). Both
scores are symmetric in i and j by negation and reversal.

**Theorem.** A sufficient condition for subexponential counting
from n alone is
\[
                    \mathbb E_{i<j}\log D_{ij}=o(n)              \tag{2}
\]
under a uniform pair of distinct receiving sites. No comparisons
with a site's own reflection are needed. Both negative charges
and positive drop times have been omitted. The growth estimate
in (2) remains open.

As in the [signed test](rank-charge-differences.md), for
\(16\le m\le n/10\) it suffices to look at the pairs with
\[
                     \min_{1\le a\le4}|j-i-am|\le7.
\]
If fewer than \(m/256\) of those pairs have \(D_{ij}>Q\),
where \(Q\ge1\), every individual pile history has score at most
\[
               \binom{n+6m+8}{6m+8}\operatorname{poly}(n,Q).   \tag{3}
\]
The counter needs none of these words or parameters.

## Recovering absolute values

Two consecutive sites cannot both receive on the same tick.
Consequently
\[
             \min(B_i(t),B_{i+1}(t))=0 .
\]
This makes ordinary integer differences useful even without
a known starting state. On a list containing consecutive sites
s and \(s+1\), take a reference z off the list. For each
site i of the list give
\[
             X_i=B_i-B_z,\qquad X_i^*=\bar B_i-B_z.
\]
On every tick \(B_z=-\min(X_s,X_{s+1})\), so we recover every
direct and reflected letter. In particular there is no need
to predict which neighbor is empty when the reflected clock
requires future input.

Use the [three shifted strips](rank-charge-differences.md#using-only-distant-pairs)
around any target site h. Use exactly the lists there, including
the extra adjacent site on each. Take z anywhere on the third
list. As in that argument, each exceptional pair rules out at
most \(3\cdot9^2=243\) of the \(m-1\) common shifts. Thus one
shift avoids all exceptions between different lists.

Take the first two lists of X and \(X^*\) readings. On either
list a fixed \((k+2n)\)-word permits at most
\[
                    C=\operatorname{poly}(n)
                             \binom{n+6m+8}{6m+8}
\]
k-words of the target pile by [positive birth replay](rank-birth-mixed.md).
Now choose a reading U from the first and W from the second
list. U, W and \(U-W\) each have cyclic score at most \(Q+1\)
by (1), allowing negation and reversal. Any two letters determine
the third, so the [first disagreement bound](rank-block-breaks.md#counting-first-disagreements)
gives joint cyclic score \(\operatorname{poly}(Q)\) for U,W.
This uses no control over pair scores within either list.

Apply the [neighborhood lemma](rank-mask-bidirectional.md#a-bound-using-neighborhoods-in-a-graph)
on the complete bipartite graph of the two lists with margin
\(2n\). Each neighborhood contains one entire list. The lemma
gives (3), with the time margin absorbed in the polynomial.
Finally if (2) holds, try all m between \(\delta n\) and
\(2\delta n\) for fixed \(0<\delta<1/20\), with \(Q=2^{\eta n}\)
for any fixed \(\eta>0\). There are \(o(n^2)\) exceptional
pairs and each counts for boundedly many m, so some m works.
The upper limit of the largest log-score divided by n is
\(O(\delta\log(2/\delta)+\eta)\). Send both constants to zero
and apply the [site counter](local-history.md).

## Short factors need only positive indicators

For \(N(W,k)\) the number of cyclic k-words, the following
conditions on the packed laps are equivalent.

* \(\max_i N(P_i,2n+1)=\exp(o(n))\), where \(P_i\) is the
  prefix mass before i.
* For every fixed **positive** integer a and \(\epsilon>0\),
  only \(o(n)\) sites i have
  \(N([B_i=a],2n)>2^{\epsilon n}\).

The first condition controls every signed indicator by
[reading the fluxes](rank-charge-bands.md#a-strip-costs-eight-charge-words).
For the converse, at a site the sum of B on any \(2n\)
transitions is at most \(3n\) since only the last episode
can contribute collisions later, and there are at most n
such extra collisions. Thus once indicators through H have
been given, the number of possible completions is at most
\[
           \sum_{d\le3n/H}\binom{2n}d\binom{3n}d
                        =2^{O(n\log H/H)}
\]
for large fixed H. This is the [large charge estimate](rank-charge-bands.md#ignoring-large-charges)
without signs. For any fixed \(\eta>0\), first choose H and
then the indicator thresholds so that \(N(B_i,2n)\le2^{\eta n}\)
off \(o(n)\) sites. The same holds for the reflected readings.

For every h enclose h in a strip of width \(o(n)\) whose
seven left and one right inputs all avoid those sites. Indeed
each exception eliminates at most seven choices on either
side, and an exterior is free. Give the first \(4n\) letters
of each direct and reflected input in two \(2n\) pieces.
They cost at most \(32\eta n\) bits altogether. The initial
lists in [strip replay](rank-birth-mixed.md#counting-consequence)
cost \(o(n)\) bits, giving every \(2n\)-step prefix mass
word at h by adding the appropriate strip piles to the
left prefix mass. Letting \(\eta\) tend to zero proves
the equivalence. This last result concerns the
[short history test](rank-block-anchor.md) only.

The [tests](test_rank_birth_differences.py) reconstruct the
unknown reference and \(3n\) transitions of every required
mass from \(4n\) letters of the differences. They use interior
and exterior strips on packed widths 16, 21 and 22, including
windows that cross the packed root. The [position checks](test_rank_charge_differences.py)
apply unchanged.

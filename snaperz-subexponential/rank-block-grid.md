# Reading both boundaries from three time delays

Take a spatial block between cuts l and r. Let \(P_j(t)\) be
the mass strictly before site j at inverse time t on the packed
lap. Use periodic indexing in time to form the following
individual integer words, each of one lap's length p.
\[
           A_h(t)=P_r(t+h)-P_l(t),\qquad 0\le t<p.
\]
Use any integer h, including negative values. Allow a block
to wrap in space, keeping the actual flux at the physical seam
zero. Adding n to the word for a wrapping block is optional.
At zero delay this is the [block mass](rank-block-mass.md)
up to such a constant. For nonwrapping blocks and
\(|h|\le r-l\) it is a mass on a [retimed row](cut-time.md).

A score g is the maximum of one and the number of distinct
length-k factors divided by k, over positive k. Factors do
not wrap. Scores below refer to separate words unless stated
otherwise.

**Three delays.** Choose any three distinct delays
\(a<b<c\), of absolute value at most H. Set
\(d=\gcd(b-a,c-a)\), \(Q=\max_{h=a,b,c}g(A_h)\). Then
\[
  g(P_l,P_r)
     \ \le\ \operatorname{poly}(n,H,Q)
                 \binom{n+2d}{2d}.                          \tag{1}
\]
In particular d can be one even for widely spaced delays.
Without the binomial cost we also get a polynomial bound on
the joint word of **all** \(A_j\) with \(|j|\le H\) and
\(j\equiv a\bmod d\).

**Two delays.** With just \(a<b\) and
\(Q=\max(g(A_a),g(A_b))\), let
\(G=\min(g(P_l),g(P_r))\). Then
\[
                       g(P_l,P_r)\le\operatorname{poly}(n,H,Q,G).
                                                               \tag{2}
\]
Only one of the prefix scores needs to be small. The delays
can be much greater than n in either bound.

## Consequences for counting

It suffices to cover all sites by blocks of width at most
\(w=o(n)\). For each block choose separately either (1) with
\(d=o(n)\) or (2) with \(\log G=o(n)\), always requiring
\(\log(HQ)=o(n)\). All little-o conditions are uniform.
This permits a sparse grid of spatial cuts and two or three
scalar histories per grid interval. The locations of the
grid and the choices of delays need not be supplied.

Indeed the two boundary words determine both exterior fluxes by
differencing. One starting list of piles inside the block then
determines all subsequent lists by the
[inverse flux rule](local-history.md#1-enough-local-information).
Thus a block gives a bound of
\(\binom{n+w}{w}g(P_l,P_r)\) for every site inside it.
Here \(\log\binom{n+w}{w}=O(w\log(2+n/w))\).
Apply the [site counter](local-history.md) from n alone.

For example, consider even and odd n alike, with no bound
assumed for any individual prefix. Suppose some individual
pile has score at least \(2^{\epsilon n}\) along a subsequence
for fixed \(\epsilon>0\). There are constants \(\eta,\delta>0\)
such that at all large n of this subsequence the following
holds. Take **any** cyclic block containing this site, of
length \(s\) in \([\delta n,2\delta n]\). Then
\[
     g(A_h)>2^{\eta n}
        \quad\text{for all but at most two of}\quad
        -\lfloor s/2\rfloor\le h\le\lfloor s/2\rfloor .
\]
Otherwise (1) gives a contradiction since \(d\le s\)
and we can choose \(\delta,\eta\) sufficiently small.
There are \(\Omega(n^2)\) such blocks. A wrapping block
can be replaced with its complement while negating the
delay, negating the word and rotating it. Rotation adds
at most one to the score. Thus the obstruction involves
\(\Omega(n^3)\) individual large scores also when using
only nonwrapping blocks and legal retimings.

The same implication holds with an arbitrary delay window
of length at most s, with all delays bounded by
\(\exp(o(n))\). If one endpoint always has subexponential
score, (2) allows at most **one** exception even among all
delays of absolute value at most \(\exp(o(n))\).

## Synchronizing the three readings

For any word of score g there are at most \(k(g+1)\)
cyclic k-factors, including for \(k>p\) by counting the p
starts. Hence any fixed letter map on a window of length
\(O(H+1)\) in a single word has score \(O((H+1)(g+1))\).
Each word with polynomial score has a polynomial-size
concatenation grammar by the
[phrase bound](local-history.md#4-bounding-the-number-of-phrases)
since \(\log p=O(n)\).

Let E be translation forward by one tick, acting cyclically.
We have
\[
 (E^b-E^a)A_c+(E^c-E^b)A_a=(E^c-E^a)A_b .                    \tag{3}
\]
Indeed \(A_h=E^hP_r-P_l\), and the coefficients of both
prefix words cancel. Each of the three differences has
score polynomial in H and Q by the single-word observation.
The [addition theorem](additive-history.md) therefore gives
a polynomial joint score for the three differences.

This also gives a polynomial joint score for \(A_a,A_b,A_c\).
For a k-factor beginning at t take the differences from
\(t-H\) through \(t+k+H-1\). For each of the three terms
\((E^j-E^i)A_h\), supply the first \(j-i\) letters of
\(A_h\) at t. These have at most \(2H(Q+1)\) possibilities
per term since they are consecutive letters of that very
word. The differences recover all k letters by induction
in steps of \(j-i\). Multiplying these three costs and
dividing the count by k preserves a polynomial bound.

## Recovering the prefixes

Set \(u=b-a,\ v=c-a\). For Y equal to \(E^a P_r\) the
joint reading now gives
\[
          (E^u-1)Y=A_b-A_a,\qquad
          (E^v-1)Y=A_c-A_a.                                \tag{4}
\]
On a time interval of length \(L+2v\) the differences
determine Y through its first L letters given its first d
letters. Indeed on offsets \(0,\ldots,v-1\) we can step
by u modulo v, adding u and then subtracting v on overflow.
This reaches all offsets from their representatives
\(0,\ldots,d-1\). Larger offsets follow by steps of v.
Even without supplying the d initial values this recovers
every difference of Y between two offsets congruent
modulo d within the first L letters.

For a k-factor at t take the joint reading starting at
\(t-2H\) and use \(L=k+4H\). This supplies
\[
        A_j=A_a+(E^{j-a}-1)Y
\]
on the desired k ticks for every indicated j congruent
to a. This proves the claim without the binomial factor.

To recover both absolute prefixes, the d starting letters
of Y come from one spatial neighborhood at one time.
Supply \(P_r\) there and the at most \(2d\) piles from
\(r-d\) through \(r+d-1\), clipped at the physical ends.
Each flux at cut r through the required steps follows
by the radius-one inverse rule on the shrinking interval.
Integrate to recover the d letters. The number of choices
is at most \((n+1)\binom{n+2d}{2d}\) since the sum of
the piles is at most n. Equation (4) now recovers Y.
Use \(P_l=Y-A_a\) and \(P_r=E^{-a}Y\). The extra margins
cover both shifts, proving (1).

## When one endpoint is already small

Assume \(g(P_l)=G\) and put \(u=b-a\). Then
\[
         A_b-E^u A_a=(E^u-1)P_l .
\]
The right hand side is small by the single-word bound.
By addition the joint reading of \(A_b,E^uA_a\) is small
and so is that of \(A_b,A_a\), by allowing u extra
letters. Reconstruct \(P_l\) from its differences and
the first u letters, at a cost of at most \(u(G+1)\)
possible starts. From \(A_a+P_l\) recover \(E^aP_r\).
As before allow H letters on either side to undo shifts.
This proves (2). For the other endpoint exchange l and r
and use delays \(-b,-a\). Each new word is a rotated
negation of one old word.

The [tests](test_rank_block_grid.py) check the finite
integrations and seed-free residue recovery on arbitrary
integer words and on packed widths through 14. They include
negative delays, nontrivial gcd and clocks extending beyond
one lap. The cone calculation is compared to direct sweeps.

# Average the interval scores at each cut before taking a local maximum

Use the [sampled interval masses](rank-block-snapshots.md) on
the inverse packed lap of width n. The gaps \(d_j=t_{j+1}-t_j\)
between samples are positive and at most B. Write E for cyclic
factor score on the relevant clock, the largest distinct
k-word count divided by k. Use the n spatial cuts with labels
\(0,\ldots,n-1\), in cyclic order. For \(i<a\) let
\[
 Z_{ia}(j)=\left(d_j,\sum_{v=i}^{a-1}x_v(t_j)\right),\qquad
 L_{ia}=L_{ai}=\log_2(2E(Z_{ia})),\qquad L_{ii}=0 .
\]
The interval is always taken in ordinary order. An oriented
reading \(Z_{ai}\) just negates the mass. Define
\[
     r_i=\frac1n\sum_a L_{ia},\qquad
     \rho_B=\frac1n\sum_h \max_{0\le e\le B} r_{h+e}.
\]
Reduce cut labels modulo n in the maximum. Thus we first
average over the other endpoint, then maximize within a
list of \(B+1\) successive cuts.

**Theorem.** For \(4(B+1)\le u\le n/16\) and
\(D=\max_i E(x_i)\) on the full physical clock,
\[
       \log_2 D=O\left(u\log(2n/u)+B(n/u)^2\rho_B\right).      \tag{1}
\]
The constant is absolute. One can set \(L_{ia}=0\) at any
cyclic distance below \(u/2\), omitting these observations.
In particular
\[
                             B\rho_B=o(n)                     \tag{2}
\]
suffices for deterministic subexponential counting from n
alone by the [site counter](local-history.md). Use
\(u=\lceil n(B\rho_B/n)^{1/3}\rceil\), increased to twice
any prescribed sublinear cutoff for omitted distances.
Indeed \(\rho_B\) stays bounded below by a positive constant
even with these omissions. Thus (2) gives \(B=o(n)\), and
the choice has \(u=o(n)\) and \(u/B\to\infty\).

For the [ordinary mean](rank-block-snapshots.md) \(\mu\)
over all nonempty proper intervals,
\[
         \rho_B\le (B+1)n^{-1}\sum_i r_i
                  \le (B+1)(1+1/n)\mu .
\]
So (2) includes the previous \(B^2\mu=o(n)\) criterion.
When the row averages are uniformly \(O(\mu)\), it suffices
that \(B\mu=o(n)\). Likewise for any spatial arrangement
where taking the local maximum increases the mean by only
a bounded factor. Growth on the packed laps remains open.

## The cost of comparing two intervals

For any set S of three or four cuts, the joint score of
**all** interval readings between them has log bounded by
\[
                  O\left(\sum_{a<i,\ a,i\in S}L_{ai}\right) . \tag{3}
\]
Here every pair in S is measured. Fix a reference cut in S.
Any two signed readings from the reference, together with
their difference tagged with the gap, have the property
that any two determine all three and a first disagreement
changes at least two. Thus the joint score of the two
readings is polynomial in the three individual scores by
[first disagreements](rank-block-breaks.md#counting-first-disagreements).
There are at most three readings from the reference, so
the [center bound](rank-charge-star.md#choosing-the-center)
on their complete graph gives (3). These readings give
every other interval by subtraction.

## Choosing the center before the strip

Take \(T=16(n/u)\rho_B\). Call a cut good if \(r_i\le T\).
At most \(n\rho_B/T=u/16\) cuts fail, and at most \(u/16\)
starts of lists of \(B+1\) consecutive cuts contain **any**
failure. The second assertion follows by applying Markov's
inequality directly to the maxima in \(\rho_B\).

Use **intervals** as vertices for the
[bound per neighbor](rank-charge-star.md). Include every
unordered pair of good cuts at cyclic distance at least
\(u/2\) with \(L_{iz}\le100T\), using its reading \(Z_{iz}\).
The vertex set is nonempty. For any good i fewer than
\(n/100\) choices of z exceed the score threshold, and the
distance and goodness requirements exclude at most
\(u+1+u/16\) more.

Fix a target site h. At each k and start on the sample clock
the center bound assigns a vertex. For **each possible center**
\(\{i,z\}\), choose the following strip and neighbors once,
using only i, z, h and the scores.

Take two lists of \(B+1\) consecutive cuts with starts at
offsets from h in
\[
                         [-7u,-u),\qquad [u,7u).
\]
Avoid lists containing a bad cut or a cut at cyclic distance
below \(u/2\) from i or z. Each center endpoint forbids
at most \(u+B+1\) starts by distance, so each range still
has at least \(2u\) choices. The two lists are disjoint.
Write J for their union. We can ensure
\[
               \sum_{j\in J}(L_{ij}+L_{zj})=O(B(n/u)T).       \tag{4}
\]
Indeed for a uniform remaining start each fixed position
in a list has point probabilities at most \(1/(2u)\).
Use \(r_i,r_z\le T\), sum expectations and take a choice
no larger than the mean. Let l be the last cut of the
left list and r the first cut of the right list. The strip
\([l,r)\) contains h in cyclic order and has width at most
\(14u\).

For each \(j\in J\) separately, choose a good auxiliary
cut a at cyclic distance at least \(u/2\) from all three
of \(i,z,j\), satisfying
\[
                  L_{ia},L_{za},L_{ja}\le100T .
\]
This excludes at most \(u/16+3(u+1)+3n/100<n\) choices
since all three cuts are good. Keep the two vertices
\(\{i,a\},\{j,a\}\) as neighbors of the center. Their
signed difference gives \(P_j-P_i\) for the prefix masses
\(P_j=\sum_{v<j}x_v\). By (3) the cost in log joint score
of comparing each neighbor with the center is
\[
                         O(T+L_{ij}+L_{zj}).
\]
The auxiliary cuts can vary with j. Thus even a costly pair
\(i,j\) or \(z,j\) is charged only a constant number of
times for this j. All intervals used by (3) are at allowed
distances.

## Counting the resulting factors

For starts assigned to this center the number of k-sample
words on the center and the chosen neighbors is at most
\[
      3k E(Z_{iz})\prod_{\text{chosen neighbors }Y}
                              4 E(Z_{iz},Y)
         \le k\,2^{O(B(n/u)T)}
\]
by (4). The center assignment uses all the vertices and
permits retaining just these neighbors. Sum over at most
\(n^2\) possible centers. This costs \(O(\log n)\) more
in the logarithm.

Differences between successive cuts in each list now give
the B outside piles at each end of the strip, adding n
when passing from cut \(n-1\) to cut 0. With the initial
strip row, [interior replay](rank-block-snapshots.md#advancing-the-unobserved-part-of-an-interval)
recovers the strip at all ticks in the k sample gaps.
A physical k-word can start at any offset in the first
gap, since the rest of that gap and the next \(k-1\)
gaps cover at least k ticks. Pay for at most B offsets
and \(\binom{n+14u}{14u}\) initial rows. Dividing by k
and taking logs proves (1).

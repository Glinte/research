# Many splits must support every early attachment

Use the [recursive splits](paired-launch.md#which-rows-and-attachments-to-count)
from **all starting phases of one packed lap** on m marks. Fix a
nonnegative integer H. For a normalized left tape x, including its
starting phase, let f be its latest first join, zero on a singleton.
Let \(u_t(x)\) be the scheduled right bond endpoint of its last mark.
Write
\[
           g=\max(f,H+1),\qquad U(x)=\max_{0\le t<g}u_t(x).
\]
The possible attachments after H that can be the rightmost latest
join start at site \(U(x)+3\). Call x complete through K if **all**
K sites
\[
                 U(x)+3,\ldots,U(x)+2+K
\]
occur as attachments to that same phased x at splits after H on
this packed lap. The witnesses can use different ambient intervals
and different right parts.

For a starting phase w count \(E_K(w)\) splits of its tree whose
join time exceeds H and whose left tape is complete through K.
Count occurrences, even for equal left tapes. Put \(b=3/2\),
\(\lambda=27/4\). There is a constant C depending only on H such
that for every \(K\ge1\), with \(\delta_K=\exp(-C b^{4K})\),
\[
 \#\{w:E_K(w)\le \delta_K m\}
                  \ \le\ 4\lambda^m\exp(-\delta_K m).          \tag{1}
\]
In fact the count holds for any family closed under taking the two
parts of the split, using that family's own attachments.

Thus near-maximal growth \(\log p_{2m}=m\log\lambda-o(m)\)
forces a **positive density** of these splits on almost every
starting phase for each fixed K. Even one missing site among the
first K at each left tape would suffice for a strict growth gap.
There is no bound required on the number of more distant choices.
If K grows with \(b^{4K}=o(\log m)\), the saving in (1) is still
\(\exp(m^{1-o(1)})\). The theorem controls the exceptional set
unconditionally. It leaves open how many such choices can actually
be realized on a large packed lap.

## A critical weight for the right part

Put \(z=1/\lambda\). On a k-mark tape let
\[
 d=3k-3-s_{k-1},\qquad
 D_j=3k-2-\max_{0\le t\le j}u_t,\qquad
 B(x)=D_{g-1}(x).
\]
Here \(s_{k-1}\) is the initial last site. These quantities are
nonnegative on 2-Dyck tapes and \(D_j\le d+1\).
For a split after H, write x for the left part of size k and v for
the right part. Let a be the initial site of the right head, h the
split time, and \(L=a-2-U(x)\), a positive integer. Then
\[
            B(w)=B(x)-L+D_{h-1}(v),\qquad D_{h-1}(v)\le B(v). \tag{2}
\]
Indeed \(B(x)-L=3k-a\), and the right part runs in isolation through
the input of update h. Its own latest first join is strictly earlier
than h by the rightmost convention. Given x and L, the time h is
the first crossing \(u_h(x)+2\ge a\), so the normalized starting
phase of v is fixed as well.

For either fixed starting phase, over all nonempty tapes v with
every cut joined by update j, one has
\[
                   \sum_v z^{|v|} b^{D_j(v)}\le \tfrac12 .       \tag{3}
\]
Here sizes count marks. To append one mark and still join by j,
the new slack d ranges from the old \(D_j\) through the old
\(d+2\), inclusively. This follows by the same first crossing
test. Earlier cuts' first joins are unchanged by extension.
Set \(F(d)=b^d/(2z)\), so \(z\sum_{i=D}^{d+2} F(i)=F(d)-b^D\).
Sum the weight \(z^{|v|}F(d)\) over each generation of this
extension tree. It starts at \(1/2\) for the singleton and loses
the corresponding summands of (3) at each generation.

## Two tail estimates

We record the quantitative estimates to permit K to vary.
For \(1<y<b\), over all 2-Dyck tapes in a fixed phase,
\[
       \sum_{|v|>N} z^{|v|} y^{d(v)}
                     \le C (b-y)^{-2} N^{-1/2}.                 \tag{4}
\]
Indeed let \(T(s)=1+sT(s)^3\) be the ternary tree series and A
the sum over nonempty tapes of \(s^{|v|} y^d\). Summing the
unrestricted extension rule with new slack from zero through
\(d+2\) gives
\[
 A(s,y)=\frac{s(T(s)-y)}{1-y+sy^3}
       =\frac{s}{1-s(T(s)^2+T(s)y+y^2)}.
\]
At z, \(T(z)=b\). The denominator on the right is at least
\(c(b-y)\) throughout \(0\le s\le z\). At \(s=z(1-1/N)\),
\(b-T(s)=O(N^{-1/2})\) by the double root at b.
Subtract the two values of A. Each term above N loses at least
a constant fraction, proving (4).

For tapes with all joins by q, the number of size n in either
phase is at most
\[
       C\lambda^n\min(n^{-3/2},e^{-cn/B_q}),
             \qquad B_q=\exp(C\sqrt{\log(q+2)}).                \tag{5}
\]
The polynomial bound is the ternary tree count. For \(n\le6q+3\)
use the [contact lift](paired-critical.md#components-of-the-controlled-swaps)
and [finite cover estimate](rank-gap-capacity.md). For larger n,
take independent spacings of law \((2/3)^{i-1}/3\) at \(i\ge1\).
Each 2-Dyck tape has probability at least \(z^{n-1}\).
Partition into disjoint groups of \(3(q+1)\) marks, discarding
the remainder. The middle \(q+1\) marks in each group have all
internal joins by q even in isolation of that group, by the
radius-one rule in mark coordinates. For either local phase this
requires a component of size at least \(q+1\), costing at most
\(C e^{-cq/B_q}\) by the [spacing estimate](paired-critical.md#two-product-laws).
Allow both local phases in each test so only internal spacings
are needed. Multiplying over independent groups proves (5) for
large q. The finitely many remaining horizons, including zero,
follow by excluding any initial spacing above \(2q+3\).

## Multiplying a loss at each split

Write \(\rho=b^{-K}\), \(y=b-\rho/32\) and
\(N=\lceil A_0\rho^{-8}\rceil\) for a sufficiently large constant
\(A_0\). Give every tape weight \(2^{-E_K(w)}\), where the
completeness test always uses the same fixed family. For a fixed
left tape x, sum \(y^{-L}\) over its observed attachments after H,
including the factor \(1/2\) if complete. This costs at most
\[
                 \frac{1}{y-1}-\rho\ \le\ 2-\rho/2 .           \tag{6}
\]
If incomplete, one missing term costs at least \(y^{-K}\).
Otherwise halving the full geometric sum saves at least one.
This is the advantage of measuring the distance from the already
reached maximum in (2).

Choose \(q=H+\lceil2\lambda^N\rceil\). A tape without a split
after H, or with left size at most N, has every join by q.
For the latter claim the attachment test uses an isolated cycle
of at most \(2\lambda^N\) phased states whenever a crossing is
needed. We can choose \(t>z\) such that
\[
 \log(t/z)\ge e^{-C_H\rho^{-4}},\qquad
 (t/z)^N\le1+\rho/64,\qquad
 \sum_{\substack{|w|>N\\ f(w)\le q}}t^{|w|}y^{B(w)}
                                              \le \rho^2/512 . \tag{7}
\]
The sum uses one phase. To see the last estimate set
\(y'=(b+y)/2\) and \(y=(y')^{1-\theta}\), so
\(\theta\asymp\rho\). By (5) the series over these tapes with
weight \(z^n e^{c'n/B_q}\) is bounded by an absolute constant
for small \(c'>0\), using the polynomial bound to power \(3/4\)
and the exponential one to power \(1/4\).
Take \(\log(t/z)=\min(c'\theta/B_q,\rho/(128N))\).
Using \(B(w)\le d+1\) and Hölder with (4), the sum in (7) costs
at most \(C(\rho^{-2}N^{-1/2})^{1-\theta}\).
Now \(\rho^{-2\theta}\) is bounded, so increasing \(A_0\) suffices.
The lower bound on \(\log(t/z)\) follows from \(\sqrt N=O(\rho^{-4})\).

For each phase the sum over family members of size above N of
\(2^{-E_K(w)}t^{|w|}y^{B(w)}\) is at most \(\rho/64\).
Induct on the upper size cutoff. Charge the short cases by (7).
For all other splits the left sum costs at most \(\rho/64\) by
induction, and attachments cost (6). The right sum through N
costs at most \((1+\rho/64)/2\) by (3) with \(j=h-1\).
Above N it costs at most \(\rho/64\) by (2) and induction.
The resulting bound is
\[
 \rho^2/512+(\rho/64)(2-\rho/2)
             \big((1+\rho/64)/2+\rho/64\big)\le\rho/64 .
\]
This accounts for both children's occurrence counts and the
possible extra split at the parent. Since \(y^{B(w)}\ge1\), (1)
follows on summing both phases and taking
\(\delta_K\le\log(t/z)/2\). For \(m\le N\) use the ordinary
2-Dyck count and the second inequality of (7).

## Several successive attachments with prescribed right tapes

There is a stronger fixed-parameter consequence. Fix positive integers
K, r and l. Take \(H\ge 2\lambda^r\). From a given phased x ask for
each of the first K sites as above and, at **each** of them, every
connected right tape of size 1 through r in the required phase.
Require the assembled tape to occur in the family with the indicated
split after H. Repeat from each assembled tape, through l consecutive
steps. Recompute U at every step. All the right tapes in this test
have latest first time below the proposed attachment time whenever
that crossing exists.

Count occurrences in w of chains of l splits after H, proceeding
down the left children, where the left tape below the last split
passes this entire branching test. Then (1) holds for this count
with some positive constant in place of \(\delta_K\) depending
on the four parameters. It is the **same bottom tape** that must
permit every continuation. The witnesses need not occur at the
same time.

Here are details. Use the proof above with
\(\rho=(b^{-K}z^r)^l/(64l)\), increasing \(A_0\) so \(N\ge r\)
and the last bound of (7) is \(\rho^2/(512l)\).
Induct on the upper size cutoff with the same target \(\rho/64\)
and with the new occurrence count in the weight.
Expand up to l successive splits down the left side, stopping
when the current tape is in the short cases of (7). Every expanded
step has left size above N. For each fixed bottom tape, reconstruct
in reverse order. One step costs at most
\[
        M=\frac{(1+\rho/64)/2+\rho/64}{y-1}\le1+\rho .
\]
This uses the full geometric sum and the same two right bounds,
retaining all right children's penalties. The contributions stopping
early cost at most
\(\rho^2(1+M+\cdots+M^{l-1})/(512l)\).
At full depth keep the bottom tape's penalties too. Ignore any
additional overlapping chains except this one.

If the branching test passes, the l-step continuation costs at
most \(M^l/2\) by this chain's penalty. Otherwise it costs at most
\(M^l-(b^{-K}z^r)^l\). Indeed at the first missing edge of a
failed prescription there is a loss of at least \(b^{-K}z^r\)
from M. For an absent site omit its whole geometric term with
the right bound, and for an absent small right tape omit its
summand from (3). These comparisons use \(z^r\le 1/2\). At any
earlier edge of the prescription the loss propagates with factor
at least \(b^{-K}z^r\), since a present prescribed tape has size
at most r and no internal split after H. If the upper size cutoff
removes an edge earlier, use that as the first missing edge.
Unused levels have upper factor M at least one. Equivalently this
is induction on the length of the failed prescription, comparing
the continuing subtree to the corresponding power of M.

Both full-depth bounds are at most \(1-4\rho\), since
\(M^l\le 1+2l\rho\). Adding the early contribution to
\((1-4\rho)\rho/64\) proves the induction. This argument places
no restriction on the other attachment choices.

## Checks on packed laps

The [scanner](paired_launch_density.py) uses one reverse lap to
collect observed levels L and another to count the occurrences
in (1). At each mark it keeps the successive strictly larger
future bond endpoints up to the packed return. These give U by
looking only before the end of the left cover or the H cutoff,
whichever is later. The [tests](test_paired_launch_density.py)
compare a literal forward calculation through seven marks and
check (2) and the finite sums of (3) through five marks.

At \(H=32\), \(K=3\), the scan finds one qualifying split at 66
of 185,444 starting phases for m=21 and 12 of 38,556 phases for
m=22. The remaining phases have none. These finite observations
do not establish the asymptotic occurrence density.

    python paired_launch_density.py 21 32 3
    python paired_launch_density.py 22 32 3

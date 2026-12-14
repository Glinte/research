# Many edges must realize different offsets in the same windows

The [strip test](rank-spread-edges.md) requires many large
offset counts if a few edges are complicated but most are
simple. The displacements can in fact be required **at once**.
There is one list of disjoint windows of the packed lap. Each
of many edge pairs has its own two fixed patterns. From window
to window every single pair must change its displacement, even
when comparing nonconsecutive windows.

This applies if the [adjacent pair ratio](rank-local-pairs.md)
D is exponential while the individual ratio E is subexponential.
It also applies to exponential **single-edge** growth if the
large individual ratios are sufficiently sparse.

## Statement

Write \(M_i\) for the collision mask across sites \(i-1,i\) on
the inverse packed lap, \(N_i(t)=M_i(-t\bmod p)\), and \(E_i\)
for the factor ratio of \(M_i\). Use \(M_0=M_n=0\). Suppose
\[
                            D\ge2^{\epsilon n}
\]
on a subsequence. There are constants \(\delta,c>0\) depending
only on \(\epsilon\) for which the following holds. Suppose a
bound \(B=2^{o(n)}\) on \(E_i\) fails at fewer than \(\delta n\)
edges. One can use \(B=E\) when E itself is subexponential.

At every sufficiently large such width one can select at least
\[
                          \frac{cn}{\log_2(2nB)}
\]
pairs of words. They all have one of the following three forms,
with the same form throughout the selection.

* \(M_l,N_l\) at different l.
* \(M_l,M_r\) at disjoint pairs of edges \(l<r\).
* \(N_l,M_r\) at disjoint pairs of edges \(l<r\).

All selected edges satisfy \(E_i\le B\). The left edges are
on one side of the site with large ratio and the right edges,
if present, on the other. For each pair choose two patterns
as in the [offset test with margins](rank-offsets.md#requiring-agreement-around-the-patterns).
Their length is \(2m\) with m dyadic, and their middle m-words
have least periods greater than \(m/8\). The scale and patterns
may differ from pair to pair.

There is one list of at least \(2^{cn}\) pairwise disjoint
equal-length intervals. In **every** interval take actual copies
of both patterns of **every** pair. On a reflected word use the
same time coordinates as on the original words, so its physical
observations are on the reflected interval. In each pair the
second start minus the first has absolute value at most \(m/32\)
and is **injective over the entire list**. In particular every
selected m is itself exponential in n.

Within each interval use its midpoint t, the first tick of its
second half in inverse time. Write j for the central site. The
occupancy row at t can be fixed across intervals on the sites
\([\min l,\max r)\), using \(j+1\) for the upper endpoint if
there are no selected right edges. So can the total mass to the
left of this strip.

The intervals can be placed inside a single
[tree of covers](rank-spread-tree.md#a-test-with-one-size-parameter)
of linear height, with at least \(2^{cn}\) of them in each
exclusive part of each split. Use a restricted count of first
occurrences as in the [offset forest](rank-offset-forest.md).
All interval starts can agree modulo
\[
               2^{\lfloor cn\rfloor}\lfloor\sqrt n\rfloor! .
\]
Thus one can also retain exponentially many disjoint subtrees of
\(\Theta(\log n)\) levels with the matching omitted particles
of that forest, using these interval starts to compare phases.

The number of simultaneous pairs tends to infinity. Thus a bound
by a constant on this number, for each fixed positive exponential
rate of the list length, would suffice for subexponential D
together with subexponential individual growth outside \(o(n)\)
exceptional edges. Whether the packed lap admits such families
remains open.

## An ordering of periodic templates

Here is the observation about separate words used in the proof.
Fix a power of two k. A template is a word with coordinates
\([-64k,64k)\). At a sample time t suppose that each of three
words agrees with its fixed template on that whole domain, with
t at a coordinate \(u\in[0,k)\) of the template. The three
coordinates may differ. The target in each word is the string
of length \(2k\) starting at t.

Order the templates by increasing least period on
\([-16k,16k)\), breaking ties arbitrarily. Call the last one
the anchor. The three targets are determined by

* the anchor coordinate v, and
* for each other template, one label giving an offset and a
  bin index in a list of at most 16 fixed pattern pairs for
  that template and the anchor.

Each indicated offset is realized by actual copies contained
in \([t-128k,t+128k)\). We give the details to ensure both
labels work with **the same** v.

Consider one of the earlier templates U with coordinate u,
and write V for the anchor. Call \([-32k,32k)\) the outer
interval and \([-16k,16k)\) the inner interval. If both outer
periods exceed \(8k\), take the outer words with their margins
at \(m=64k\). The displacement \(u-v\) determines u given v.
Likewise if both inner periods exceed \(4k\) take the inner
words with their margins at \(m=32k\).

Otherwise the inner period p of U is at most \(4k\). Unless
both outer periods exceed \(8k\), one of the following applies.

* If the outer period of U is at most \(8k\), it stays the
  same on the inner interval. Take \(r=16k\).
* Otherwise V has outer period at most \(8k\). This period
  persists even on \([-8k,8k)\). Take \(r=8k\).

Here a subinterval containing two full periods retains the
least period by the primitive rotation argument of the
[offset proof](rank-offsets.md#counting-the-phases-in-one-group).
In both cases U has period p on \([-2r,2r)\) and V has least
period at least p on \([-r,r)\), by the ordering.

Take the smallest dyadic m at least \(2p\), so \(m<4p\) and
\(m\le r\). As in that proof, choose once and for all a start
a in \([-r,r)\) of an m-word in V lying there with least
period greater than \(m/8\). Otherwise overlaps would force
a common period at most \(m/8<p\) throughout \([-r,r)\).
At this start U has coordinate \(a+u-v\). Partition residues
modulo p into consecutive bins of size \(\lfloor m/32\rfloor+1\)
except for a possibly shorter last bin. There are at most 16.
Let i be the distance from the left edge of the bin to the
residue of \(a+u-v\).

Use the m-word at \(a+u-v-i\) in U, with its margins. Its
residue is fixed by the bin and it has least period p.
It fits in the periodic region since
\[
                 |u-v|+i+m/2<r .
\]
The word in V has its margins too. Their displacement is i.
The bin and i recover u modulo p given v, enough for the
target on \([u,u+2k)\). This proves the observation. If a
pair of streams is listed in the opposite order, exchange its
two patterns and negate the recorded displacement.

## Fixing the templates and the local state

Put \(\alpha=\epsilon/100\). Choose a site j with large ratio
in \(M_j,M_{j+1}\). Choose a sufficiently small fixed
\(\rho>0\) with \(\rho<1/4\) and set \(b=\lfloor\rho n\rfloor\).
We require
\[
                   \binom{n+2b}{2b}\le2^{\alpha n}
\]
for large n, possible by the elementary binomial bound. Take
\(\delta<\rho/4\). Then \(j\ge b\). Otherwise the
[strip estimate](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
with left exterior zero would give exponential individual
ratios above B at every \(j<r\le j+b\).

Choose
\[
             s=\left\lfloor
                 \frac{\alpha n}{20\log_2(1024nB)}
                     \right\rfloor
\]
different left edges \(j-b<l\le j\) with \(E_l\le B\).
If \(j<n-b\), choose as many different right edges
\(j<r\le j+b\) with \(E_r\le B\), pairing them arbitrarily
with the left edges. Otherwise use the constant right edge n
for all s. In either case these choices exist since
\(s\to\infty\) and \(s=o(n)\). For each pair use the triple
\(M_l,N_l,M_r\).

At the central site choose a dyadic k at least \(2n+2\)
giving at least \(2^{90\alpha n}k\) different nonconstant
adjacent-mask words. Indeed extending one representative of
each word at a maximizing length costs a factor \(O(n)\) in
length and fewer than k lost starts. Take the earliest
occurrence of each k-word **in ordinary output order** at j.
Read these occurrences in inverse time, writing t for the first
tick of each reversed occurrence. Discard times for which
\([t-128k,t+128k)\) would not fit, at cost \(O(k)\) samples.

For each of our at most \(3s\) streams there is a list of at
most \(131(B+1)+1\) templates covering all samples. Use the
[template construction](rank-offsets.md#a-linear-number-of-templates-at-one-scale)
on length-\(130k\) words centered at t. A saved interval of
length at most \(131k\) covers starts in its first k positions.
The origin \(65k\) ticks after its start gives the required
template and coordinate. A reflected mask has ratio at most
\(B+1\). Fix the template choices by pigeonhole at cost at
most \(2^{\alpha n}\) possibilities.

Also fix the occupancy at time t of the union of the strips,
which is contained in at most \(2b\) sites, and the total mass
strictly to their left. This costs at most
\((n+1)2^{\alpha n}\) choices. The resulting family F has
\[
                         |F|\ge 2^{80\alpha n} k .
\]
At every triple, its three targets of length \(2k\) determine
the original adjacent-mask k-word. Indeed the fixed data give
the initial strip row and prefix mass. The strip decoder uses
at most \(k+n+1\le 2k\) symbols. The k-words were distinct,
so **for each triple** its anchor coordinate and two offset
labels together are injective on F.

## Requiring many labels to change at once

For each of the two label maps in a triple call a value frequent
if it occurs on more than \(|F|2^{-20\alpha n}\) samples.
There are fewer than \(2^{20\alpha n}\) frequent values of
each map. By the injection at most
\[
                           k\,2^{40\alpha n}
\]
samples have both labels frequent. Discard such samples for
every triple at once, losing \(o(|F|)\) in total.

At each triple and remaining sample designate one nonfrequent
label and record **which map and which bin**, without fixing
the displacement. Fix these choices for every triple at cost
\(32^s=2^{o(n)}\). Thus the pattern pairs are now fixed.
At least a third of the triples use the same one of the three
forms in the statement.

Finally fix t modulo \(2^{\lfloor\alpha n\rfloor}\lfloor\sqrt n\rfloor!\).
There remain N samples with
\[
                      N\ge |F|2^{-2\alpha n}.
\]
In each selected pair any one displacement occurs on at most
\(N2^{-18\alpha n}\) of these samples. In particular a constant
right edge cannot participate. Its middle word would require
\(m<8\), giving just offset zero. No independence of the
different displacement maps is assumed.

## Selection throughout the tree

Use the length-\(256k\) intervals centered at these N samples
for the restricted count. Every one is a first occurrence in
ordinary order at j, since it includes its original first word
at a fixed position. In the
[tree construction](rank-spread-tree.md#reusing-the-same-optimization-on-both-branches)
take \(q>8/\alpha\) fixed and \(d_0=\lfloor\alpha n\rfloor\).
As in [the restricted count proof](rank-offset-forest.md#building-the-tree-using-just-these-occurrences),
the initial maximizer has count at least \(N2^{-4n/q}\),
which exceeds \(2^{4d_0}256k\). The resulting synchronized
tree has linear height. Each exclusive part contains at least
\(N2^{-2\alpha n}\) of the intervals.

Choose \(\lfloor2^{\alpha n}\rfloor\) intervals inside each
exclusive part of the last level. Require disjointness and
avoid reusing a displacement on **any** of the selected pairs
anywhere in the tree. Each choice forbids at most
\[
                     512k+sN2^{-18\alpha n}
\]
samples. There are at most \(2^{d_0}\) terminal parts by
disjointness and the count guarantee of the tree test.
The total forbidden is \(o(N2^{-2\alpha n})\), so greedy
selection works throughout. Every earlier exclusive part
contains a terminal part. The
[matching forest selection](rank-offset-forest.md#keeping-many-copies-of-a-block-of-levels)
also applies, since the samples agree modulo
\(\lfloor\sqrt n\rfloor!\), the local width losses to the
exclusive parts are bounded and each such part contains samples.
Decreasing c as necessary proves all the claims.

## A bound for arbitrarily many joint readings

The common anchor also gives a direct quantitative extension of
the [two-word offset bound](rank-offsets.md) to arbitrary words.
For s finite words \(W_1,\ldots,W_s\) of equal length over any
alphabets put \(E_i=g(W_i)\) and \(H_{ij}=H(W_i,W_j)\), the
offset count with margins and least-period condition. Then for
an absolute constant C
\[
  \boxed{\displaystyle
  g(W_1,\ldots,W_s)
  \ \le\ C^s\Big(\prod_{i=1}^s E_i\Big)
          \max_{1\le j\le s}\prod_{i\ne j}H_{ij}.}
\]
Here \(g\) counts distinct ordinary factors divided by length,
maximized over positive lengths and taking at least one.
There is no loss depending on the length of the words.

Indeed at dyadic k discard the \(O(k)\) joint starts lacking
the radius-\(65k\) windows. Group the others by the templates
above, at cost \(\prod_i (131 E_i+1)\) choices. Choose a
single anchor j of largest inner period in the group. The
proof for each earlier template and the anchor used only
the two templates and this ordering, so it applies to every
other field. The anchor coordinate and the actual offset
labels give at most
\[
                         k\prod_{i\ne j}16H_{ij}
\]
joint length-k factors in the group. Extending to the next
dyadic length and charging the starts too near the right
boundary proves the claim at all lengths.

In particular in the [strip decoder](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
write
\[
  h_1=H(M_l,N_l),\qquad h_2=H(M_l,M_r),\qquad h_3=H(N_l,M_r).
\]
Its three-word input has factor ratio at most
\[
             O\!\left(E_l^2 E_r\max_{i<j} h_i h_j\right)
\]
since \(g(N_l)\le E_l+1\). This removes the grammar size
conversion from the estimate on that input.

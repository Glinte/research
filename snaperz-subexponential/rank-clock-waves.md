# Disagreements moving outward on both collision clocks

A single large cut ratio forces two outward sequences of
disagreements through nearby edges. One sequence moves to
earlier times and one to later times. This happens after
aligning just **one incoming mass history**. The outgoing mass
and all intermediate histories are free.

We first give an exact test on two time intervals. We then
show when exponentially many disjoint intervals must pass
the test for **every pair** among them. One can demand
repeated tests on separate parts of each interval with
the same alignment throughout. This gives a spatial
alternative to the [exchange bound](rank-clock-global.md)
using only one simple cut. In particular it applies if
the test begins at the head.

Use the inverse packed trajectory x from the root with period p.
For cuts \(0\le i\le n\) write
\[
 P_i=\sum_{v<i} x_v,\qquad
 M_i=[x_{i-1}>0][x_i>0],\qquad
 \bar P_i(t)=P_i(-t),\qquad N_i(t)=M_i(-t)
\]
with exterior zero masks. Take cyclic extensions for indexing.
Use \(G_i=g(P_i), E_i=g(M_i)\), with g the maximum over positive
k of the number of different k-words divided by k, without
wrapping and with minimum one. Since \(M_i=[P_i'=P_i+1]\)
we have \(E_i\le 2G_i\). A prime means one inverse tick.

## One comparison

Fix cuts \(0\le l<j\le r<n\). On two samples based at t and u
compare the ordinary readings at offsets w, meaning inverse
times \(t+w,u+w\), and the reflected readings at those same
offsets, meaning inverse times \(-t-w,-u-w\). Suppose the
following data agree.

* The incoming mass \(P_l\) on \([A-n,B]\).
* The strip on sites \([l,r)\) at offset A on the ordinary
  reading and at B on the reflected reading.

The reflected incoming mass agrees throughout \([A,B]\).
In fact [particle retiming](peak-gap-reflect.md) gives, for any
rank \(1\le h\le n\),
\[
 [\bar P_i(z)\ge h]=[P_i(z-n+h)\ge h].                    \tag{1}
\]
Indeed rank h at inverse time v has the same position at
inverse time \(-v-n+h\). This is where we use the packed
reflection on actual rows.

Suppose the two \(P_j\) readings differ at a w with
\(A\le w\le B-n\). Take a rank h between their masses,
greater than the smaller one and at most the larger.
Then \(\bar P_j\) differs at \(w+n-h\). For each \(j\le i\le r\)
let \(f_i\) be the earliest disagreement on \(M_i\) in
\([A,B)\) and \(g_i\) the latest one on \(N_i\) in \((A,B]\).
All exist, and
\[
 f_r<\cdots<f_j<w\le w+n-h<g_j<\cdots<g_r.               \tag{2}
\]
Thus on any outer edge the two disagreements must span
at least \(2(i-j)+2+n-h\) ticks. Every possible w and h
has to fit within the *same* two sequences.

To prove this, until the first discrepancy on \(M_i\),
the two strips \([l,i)\) advance identically. The incoming
flux is \(P_l-P_l'\), every internal flux follows from
the row, and the outgoing flux at i is
\[
          x_{i-1}(1-M_i)-[x_{i-1}>0].
\]
This is the [strip update](rank-spread-edges.md#the-two-exterior-edges-of-a-strip).
Hence a discrepancy on \(P_j\) requires a strictly earlier
one on \(M_j\). For \(i<r\) a discrepancy on \(M_i\)
requires a strictly earlier one on \(M_{i+1}\) since both
piles read by \(M_i\) belong to the longer strip. Apply
the same argument at decreasing offsets on the reflected
side to obtain the other half of (2).

### Deleting a gap between scans

Fix \(j\le a\le r\), put \(d'=a-j\), and choose a split b
with \(A+d'\le b\le B-d'\). Read

* one ordinary collision bit at each offset from A through
  \(b-d'-1\), in increasing order,
* one reflected collision bit at each offset from B down
  through \(b+d'+1\), in decreasing order.

On each scan choose any nonincreasing sequence of cut indices
in \([a,r]\). These readings distinguish the two samples.
The rule may even change the next cut based on earlier bits,
using the same deterministic rule on each sample.

Indeed if the ordinary transcript agrees, the two strips
\([l,a)\) agree at offset \(b-d'\) and throughout the scanned
prefix. Apply the same update as above, truncating to the
next requested cut after each step. Even without more bits
one can then drop the rightmost site on each step. The
discarded site supplies the last right support required
for that update. This gives agreement of \(P_j\) through
b. The reflected transcript similarly forces agreement of
\(\bar P_j\) from b onward. But if \(w>b\), then \(w+n-h>b\)
as well. This contradicts (1). In particular all these
tests may omit the \(2d'+1\) offsets around the split.
Each full one-direction scan also distinguishes the samples
by the same proof.

## Repeated tests at two scales

Fix \(0<\epsilon\le1\) and suppose
\[
                        G_j\ge2^{\epsilon n}.
\]
This covers exponential growth of an individual mask after
decreasing the rate if necessary. Fix \(0\le l<j\le r<n\),
put \(d=r-l,\ C_d=\binom{n+d}{d}\), and take an integer \(m\ge1\).
We require
\[
                 \log_2 G_l + m\log_2 C_d\le\delta n.       \tag{3}
\]
Here and below \(\delta,c>0\) are sufficiently small constants
depending only on \(\epsilon\). The conclusions hold for all
sufficiently large n. For instance one can use \(l=0\) when j
is near the head. For fixed m the width d can be a small
linear fraction of n. For bounded d one can take m of order
\(n/\log n\) if the incoming mass ratio is subexponential.

There are at least \(2^{cn}\) disjoint intervals \([t,t+K)\)
of the packed lap with the following properties. Use a
maximizing length k for \(G_j\). The lengths satisfy
\[
       2^{cn}k\le L,\qquad 2^{cn}L\le H,\qquad
       K/H\le(2m)^{O_\epsilon(1)} .
\]

* All samples agree on \(P_l\) from offset \(-n\) through K.
  There are m common windows \([A,B]\) of length \(4H\)
  inside \([0,K)\), with gaps at least H. In each, all
  samples have common strip states on sites \([l,r)\)
  at the ordinary start A and the reflected end B.
* In **each** window of **each** sample t select at least
  \(2^{cn}\) offsets w in \([A+H,A+3H)\), mutually separated
  by at least \(12L\). The k-word on \(P_j\) starting at
  \(t+w\) has never occurred earlier on the lap. The offsets
  may depend on the sample.
* In each window, every pair of samples passes (2) and all
  the split and moving scan tests above. The central \(2H\)
  of the later window contains a fresh word which alone
  forces a difference. Even if one sample is translated
  by up to \(H/4\) ticks in either direction, the \(P_j\)
  words in the full window still differ.
* For every pair of samples, near **every selected w of
  either sample**, **every** \(M_i,N_i\) for \(j\le i\le r\)
  differs between the samples. Here near means some offset
  in \([w-3L,w+3L]\), possibly different for each reading.

In particular both readings of each outer edge differ
on exponentially many disjoint stretches, even inside one
common window. Just (2) by itself would allow only one
early and one late disagreement.

## Aligning at other cuts

There is a simultaneous version. Choose a set of incoming
masses \(P_s\) with \(l\le s<j\), including \(P_l\), and any
set of outgoing masks \(M_i,N_i\) with \(j\le i\le r\).
For (3) use the stronger budget
\[
       m\log_2 C_d+\sum_X\log_2(2g(X))\le\delta n             \tag{4}
\]
over these chosen readings X. In particular both masks of
one cut cost at most \(2\log_2(2E_i+2)\) since reflection
adds at most one to the ratio. If desired choose the
outgoing mass \(P_i\) in place of its two masks, paying
\(\log_2(2G_i)\) and getting the **same shift** for both.

Each chosen reading X then has a fixed template and a
shift \(\rho_X(t)\) per sample. They satisfy
\[
 X(t+v)=X_*(v+\rho_X(t))\quad(-2K\le v\le 3K),\qquad
 |\rho_X(t)|\le H/8,\qquad \rho_{P_l}(t)=0 .
\]
Aligning on X means comparing offsets v of sample t with
\(v+\rho_X(t)-\rho_X(u)\) of sample u. For **every** pair
and **every** selected w of t the following hold.

1. Align on any chosen incoming mass. Each outgoing mask
   \(M_i,N_i\) for \(j\le i\le r\) differs near w. This
   includes all outgoing masks without any ratio hypothesis
   on them.
2. Align on any chosen outgoing mask. At **each** incoming
   cut \(l\le s<j\), the mass \(P_s\) differs near w and
   the pair \((M_s,N_s)\) differs near w. This includes
   all incoming cuts without any ratio hypothesis on them.

For a chosen incoming X and outgoing Y put
\[
      e(t)=\rho_Y(t)-\rho_X(t),\qquad h=e(t)-e(u).
\]
Thus on **sample t itself**, near every selected w we have
\[
     X(t+v)\ne X(t+v+h),\qquad
     Y(t+v')\ne Y(t+v'-h)                                  \tag{5}
\]
for some \(v,v'\in[w-3L,w+3L]\). The same h must work
in all m windows, for exponentially many separated tests
per window. The opposite signs follow from aligning on Y
and on X respectively. Every such e is therefore injective
over the samples. All these differences can even be required
to have \(|h|\ge2^{cn}\) by thinning. At most
\(2^{cn+1}\) other samples per pair of readings could be too
close to any given sample, so use a greedy selection and
decrease c.

These are restrictions on both sides of each displacement.
For example a long pattern with a single break of periodicity
may have many different translates. It cannot supply (5) if
the shift preserves the underlying period and only a few
of the separated tests see a change. If \(l=0\) then (5)
is impossible for any chosen outgoing reading, recovering
propagation near the head. For an interior strip neither
the growth bound nor the exclusion of (5) is proved here.

## Finding enough first occurrences

Mark the first start of every k-word of \(P_j\). There are
at least \(k2^{\epsilon n}\) marks. Partition the lap into
bins of length \(2^a k\), \(a=\lfloor\epsilon n/8\rfloor\),
padding the last bin and then adding empty bins to reach a
power of two. At least \(2^{7\epsilon n/8}\) bins are
nonempty. Their binary tree has height at most \(2n+1\)
since \(p<4^n\).

Put \(D=\lfloor\epsilon n/128\rfloor,\ Q=2^D\).
Starting at the top, descend D levels at a time. At some
such step there are at least \(2^{\epsilon n/2}\) nodes
each with at least \(Q^{\epsilon/16}\) nonempty descendants
D levels below. Otherwise the counts of nonempty nodes
at the visited levels satisfy
\[
        U_0=1,\qquad
        U_{z+1}\le Q^{\epsilon/16} U_z + Q2^{\epsilon n/2}.
\]
Even multiplying by Q for a final partial step gives
at most
\[
 (2n+2)Q^2\,2^{\epsilon n/2+\epsilon(2n+1)/16}
\]
nonempty bins, a contradiction. Each resulting node is a
block of length \(QL\), with \(L\ge 2^a k\). Discard blocks
within \(100QL\) of either lap boundary, losing only a
constant number. Keep every other surviving block.

Inside **each** block find a subblock of length K with
\(K/H=2^b\) equal children of length H, where
\[
 b=\left\lceil(64/\epsilon)\log_2(16m)\right\rceil .
\]
Require at least \(16m\) of the children each to have at
least \(T=Q^{\epsilon/64}\) marked L-bins, meaning bins
containing a mark. To find this subblock descend b levels
at a time through the D levels. If there is no such
subblock, every node has fewer than \(16m\) children
with at least T marked bins. Count the marked bins
inside all other children and continue only on those
with at least T. At a final partial step a node has
at most \(2^b\) bins. This bounds the entire count by
\[
        (D+1)(16m)^{D/b}2^b T < Q^{\epsilon/16}
\]
since \(m\le n\) by (3). This contradicts the choice of
the block.

Choose one such subblock per block. Retain a common depth
and a common list of m rich child indices q, counting from
zero. Choose these at least five apart and at least three
indices away from either end. Indeed discarding the three
outermost indices on either side and then selecting
greedily leaves enough. The number of classes is at most
\((D+1)2^{bm}\). The widths K, H and L are now common,
and \(H/L\ge T\).

## Fixing the templates and the strip states

Use the [template cover](rank-offsets.md#a-linear-number-of-templates-at-one-scale)
at length K for the chosen readings. Its proof works
unchanged for arbitrary integer K. For a reading X
there are at most \(67g(X)+1\) templates covering all
the subblock starts z. Each start corresponds to some
coordinate in \([0,K)\) on its template with margins
at least \(32K\). Indeed one saves the earliest uncovered
length-\(66K\) word and the next \(K-1\) starts repeatedly.
Except for the first, every saved start gives K fresh
length-\(67K\) words by extending to the left by one
through K ticks. These starting ranges are disjoint.

Keep the same template and the same bin of its coordinate,
of size \(H/8\), on each chosen reading. Subtract the
within-bin offset for \(P_l\) from z to get t. Every
adjusted coordinate differs from its bin origin by at
most \(H/8\), with zero difference for \(P_l\). This
gives the shifts claimed above. When using an outgoing
mass template, both masks have this same shift since
(1) and the mass differences give them within the margins.
All samples have room on both sides, and the original
spacing ensures that even small translations cannot
interchange two samples in time.

For a chosen child q set
\[
                 A=(q-1)H,\qquad B=(q+3)H .
\]
All its marks now have offsets in \([A+H,A+3H)\).
In each child retain one mark in every thirteenth marked
L-bin in order, hence at least \(T/13\) marks spaced at
least \(12L\) apart. They give the selected offsets w.
For any two samples, a k-word at such a mark of the later
sample has no earlier copy, proving the claimed difference
even with a small translation.

Finally retain fixed ordinary and reflected endpoint states
for each common window as in the one-comparison test. This
costs at most \(C_d^{2m}\) classes since the d piles have
total at most n. The window conclusions involving (2)
and the scans follow at once, as \(k+n=o(H)\).

All the subdivisions so far cost at most
\[
 O(\log n)+O_\epsilon\left(m\log_2 C_d+
                               \sum_X\log_2(2g(X))\right)
\]
bits of the logarithm of the family size. Indeed
\(C_d\ge n+1,\ C_d\ge2^d\), so \(bm=O_\epsilon(m\log C_d)\)
and the extra b bits per reading also fit since there are
at most \(2(d+1)\) readings. Thus by choosing \(\delta\)
small enough we still have at least \(2^{\epsilon n/3}\)
samples.

## Testing every selected offset of either sample

The remaining point is to enforce all these comparisons
without fixing strip states at exponentially many times.
For each chosen alignment X use the coordinate
\[
              y=v+\rho_X(t)
\]
at offset v of sample t. The reading X agrees across
samples in this coordinate. Place a directed edge from
sample t to sample u if the required disagreement for
this alignment fails at any selected offset w of **u**.
Use all the alignments in one graph.

Fix t and X. Round the aligned coordinate of the offending
mark of u down to a multiple z of L. There are \(O(Q)\)
choices since \(K\le QL\). The interval
\[
                [z-L,z+3L]
\]
is contained in the tested neighborhood of that mark in
aligned coordinates. Throughout this interval the offending
reading in u agrees with the one in t. The fresh k-word
of u lies within \([z,z+2L-n]\) for large n.

For a fixed z and offending reading we bound the number
of possible u.

* Suppose the alignment is an incoming \(P_s\) and the
  offending reading is an outgoing \(M_i\). All candidate
  samples have common \(P_s,M_i\) on this interval. At
  most \(C_d\) samples are possible. Two with the same
  strip on \([s,i)\) at z would give the same \(P_j\)
  through \(z+2L\), copying the later sample's fresh word
  onto the earlier one.
* With \(N_i\) instead use the reflected strip at \(z+2L\).
  The reflected incoming mass is common on \([z,z+2L]\)
  by (1). Thus equal strips there at the right endpoint
  force equal reflected \(P_j\) back to z, hence equal
  ordinary \(P_j\) on \([z,z+2L-n]\), again by (1).
* If the alignment is an outgoing mask and an incoming
  \(P_s\) agrees, the same arguments apply with the roles
  of the fixed readings interchanged. If the incoming
  **pair of masks** agrees, partition further by \(P_s\)
  at \(z-L\), costing at most \(n+1\). The
  [clock rule](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
  then gives the common \(P_s\) through \(z+2L\) from
  this pair, using at most n ticks of extra margin.
  This suffices in both directions.

Consequently the maximum outdegree is at most
\(O(n^3 Q C_d)\), regardless of the indegrees. In every
induced subgraph some vertex has total degree at most
twice this bound on outdegree. Greedily keeping such a
vertex and deleting all its neighbors gives an independent
set of size at least \(2^{\epsilon n/4}\) for small enough
\(\delta\). This proves all required disagreements. The
use of directed edges is important. No common set of
exponentially many fine positions had to survive a
pigeonhole argument across all the samples.

## Other local decodings

The period failures (5) need only a local bound on ambiguity.
Let a target word W and polynomially many readings have the
same length \(p<4^n\), with \(g(W)\ge2^{\epsilon n}\) and
\(\sum_X\log_2(2g(X))\le\delta n\). For any list of pairs
XY suppose that on each interval the two readings with
polynomial margins determine the W word there up to at most
\(2^{\delta n}\) possibilities. Take \(m=1\). There are
exponentially many disjoint samples with common templates,
each having exponentially many separated selected positions
where (5) holds for every listed pair and every other sample.

Indeed mark first occurrences in W and use the same tree
and templates, omitting the strip states. For each XY use
both alignments in the directed graph. At fixed z the pair
on \([z-L,z+3L]\) allows at most \(2^{\delta n}\) words
on \([z,z+2L]\). Two candidates with the same word would
copy the later mark. This replaces the strip bound and
proves the assertion.

In particular take the [visible marked mask](rank-visible.md)
at even width for W and the four plain masks
\(A=M_j,B=N_j,C=M_{j+1},D=N_{j+1}\) as readings. If the
marked ratio grows exponentially with subexponential plain
ratios, the [local decodings](rank-visible-triangle.md#a-mark-readable-from-any-two-of-three-masks)
apply to AB, AC, BC and AD. All four relative shifts must
therefore change both templates near the same separated
positions as in (5). This argument only uses a local
decoding for each displayed pair.

## Finite comparisons

The [checker](rank-clock-waves.py) verifies the one-comparison
test at widths 16, 21, 22, 27, 28, 30 and 32. For window
length \(2n\) and strip widths 2, 3 and 5, use every left
cut divisible by eight and every target cut in the strip.
Group by the required common data and take one example per
distinct central mass word. This gives 10,262 comparisons.
For each lower cut a the longest possible match in either
direction uses the largest still available matching edge
at each tick, keeping all possible continuations on smaller
edges. The two maxima must sum to less than \(B-A-2(a-j)\)
to rule out a matching split.

For a concrete repeated test at width 32 use \(l=16,j=17,r=21\)
and samples at inverse times 1920 and 2424. The incoming mass
agrees from offset \(-32\) through 146. In the two windows
the first and last disagreements measured from each start are

| Window | Edge 17 | Edge 18 | Edge 19 | Edge 20 | Edge 21 |
| --- | --- | --- | --- | --- | --- |
| \([0,64]\) | 20, 60 | 19, 61 | 18, 62 | 17, 63 | 16, 64 |
| \([82,146]\) | 4, 44 | 3, 45 | 2, 46 | 1, 47 | 0, 48 |

This checks the two sequences and all scan choices on actual
intervals. It makes no claim about asymptotic growth.

    python3 rank-clock-waves.py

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

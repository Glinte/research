# What the head predictions imply for rank counting

There are three consequences of the
[finite prefix transfer](rank-transfer-prefix.md).

* On the original packed lap the head factor ratio and prediction
  parameters bound the [first component count](rank-prefix-duration.md).
  No isolated profile ratio is needed here.
* Adding the earlier pooled or individual profile hypotheses bounds
  the **whole** [rank merge count](rank-merge.md) J. Thus those
  sufficient conditions also pay for a decomposition in time and
  rank. Separate site histories alone have no such implication on
  [general inputs](local-history-feedback.md).
* An alternative hypothesis at a long opening is that its key
  predicts a few more particle positions. With sufficiently few
  alternatives this bounds the **period itself**, without any
  assumptions inside isolated intervals.

## One active interval of sites

Use inverse time, width n, prediction radius \(R\ge1\) and
the observations, clocks, child selections, exceptions and keys of
the prefix transfer. Write \(D_0\) for the cyclic factor ratio of
\(W_0=(x_0,s_1)\) alone, Q for the clock bound and E for the
exception bound per width and site. For the first component and
period conclusions impose the prediction rules only at the root,
even when some sources send child rows.

Fix a k-window of observations. Consider an interval of sites
\([a,j]\) each occupied at least once in that window. Retain all
their k occupancy histories together. In particular with a equal
to zero we may take the maximal such prefix. As in the
[sliding window proof](rank-window.md#what-one-row-specifies),
the corresponding component row at the last ordinary output
is readable from these histories. Reversing the time direction
just exchanges the two ends of the window.

Set \(h=n+3R+2,\ L=k+2nh\). During the transfer towards j use
\[
           I_i=[t-(j-i)h,t+k+(j-i)h)
\]
and write \(I_i^+\) for its extension by R on both sides.
At every step \(a<i\le j\) both columns \(i-1,i\) have a positive
observation in the common k-window. Thus neither an empty column
nor a whole source on \(I_i^+\) is possible. Only the ordinary
deterministic step or an exemption can occur. Keep a copy of
the k actual occupancies as each column is produced. Any erasures
in the predictor's own list leave this copy intact.

### Starting at the head

For \(a=0\) the entire transfer starts at the root head. There
are at most \(QD_0L\) initial words off the clock seam and at most
L starts meeting it. On an exempted step the root row at a charged
endpoint and its offset specify the entire k-window. As in the
[prefix bound](rank-transfer-prefix.md#proof-by-skipping-empty-columns),
there are at most \((2L+2n+4R+1)E\) such possibilities per site.
Thus for each j there are at most
\[
                 N(k)=L(1+QD_0)+n(2L+2n+4R+1)E                 \tag{1}
\]
joint histories on the active prefix. The count also holds if
we retain every deterministic intermediate word on its own
\(I_i\) off the charged starts. We will use these intermediate
words to read an opening key below. For charged starts it is
enough to count the actual occurrences modulo p.

In particular \(C_0(k)\le n N(k)\). At \(k\ge2nh\) this gives
\[
                  C_0(k)/k\le P_0=6n(1+QD_0+nE).
\]
The right side is independent of R. One may restrict \(D_0\)
to the lengths of initial words actually used.

### Starting later in the row

Now impose the full [finite rectangle](rank-transfer-windows.md)
hypotheses and use its pooled head bound A. Start the same transfer
from the local head. Any whole-source restart or child stop must
be at or before a. A skip from an empty column cannot pass a
since a is active. If a selected child ends at an empty site
\(e\le j\), necessarily \(e<a\), so the entire target interval
still lies ahead. Otherwise the child contains **all** the target
sites. Its initial window is available exactly as in the
[one-site proof](rank-transfer-prefix.md#proof-by-skipping-empty-columns).
An exception at any stage fixes the joint history by isolation.

Consequently, for a given local width, a and j the same bound as
in that proof covers the joint histories obtained without a child
stop, namely at most
\[
       L+QAL+2+j\big((n+1)QAL+(2L+2n+4R+1)E\big).
\]
Count the union once over at most \(n^3\) triples of local width
and target endpoints. The actual history stays unchanged at a
child stop and the local width strictly decreases. This bounds
\(C(k)\) by a polynomial times k, proving
\[
                     J\le\operatorname{poly}(n,R,Q,A,1+E)
\]
by the [sliding window theorem](rank-window.md).

The same proof works with the
[individual profile hypothesis](rank-transfer-seeds.md) in
place of A, with the opening ambiguity required there or with
[no selections](rank-transfer-prefix.md#compatibility-with-individual-profile-bounds).
Indeed that argument bounds precisely the pool of original source
head factors at lengths at least an auxiliary subexponential S.
Apply the present bound at \(k\ge S\), so every head charge is
at length at least S. Shorter lengths are covered by
[extension](rank-window.md#only-large-windows-need-a-bound).
In particular the [opening-only version](rank-source-reflection.md)
with no selections also gives subexponential J under its stated
subexponential hypotheses.

## Predict a short list of particles instead of bounding profiles

Choose \(2\le d\le n\) and a threshold
\(U\ge2nh\) passing the [duration test](rank-prefix-duration.md).
Keep the root predictions but impose no child hypotheses.
For each inverse source opening at site i, let c count the
particles strictly before i. Use only sources of length at
least U. Require that, for fixed i, c and **opening key**,
the positions of particles
\[
                      c+1,\ldots,\min(n,c+d-1)
\]
on the opening tick have at most B different lists, \(B\ge1\).
Allow exceptions included in E at that opening. Here B replaces
the multiplicity parameter in the duration theorem and is a
different statistic. In particular \(B=1\) if every such source
selects the whole suffix and the key predicts that row.

**Bound.** For an absolute constant C,
\[
              p+1\le U(CdP_0^2 B)^{\lceil n/d\rceil}.           \tag{2}
\]
For example, suppose \(R,Q,D_0,1+E\) are subexponential and the
whole suffix is selected on all long sources. Take d sublinear
and growing faster than \(\log(nP_0)\), and
\(U=\max(2nh,\operatorname{Cat}(d-2))\). Then (2) is
subexponential. This conclusion requires no profile ratio or
prediction at any smaller width. More generally the same choice
works if \(\log B=o(d)\).

### Recovering the marked prefix

Use a free interval I at m, a cut \(m-d<c<m\) and \(k=k_m\)
as in the [duration proof](rank-prefix-duration.md#bounding-how-many-long-gaps-close-inside-i).
Write t for the ordinary close after at least k free outputs.
Discard at most the first tick of I so that \(t-1\) also lies
in I. At \(t-1\) particle \(c+1\) is at some site i and the
preceding site is empty. This is the inverse source opening
since the cut is in contact at t. On \([t-k,t]\) all cuts
through c meet. Hence every site from zero through i is active
there.

For \(0\le r<k\) consider the ordinary \(2k\)-window ending at
\(t+r\). Apply (1) with target \(j=i\), in inverse time.
From each uncharged history we can locate t for fixed c.
In the last k ordinary outputs the first contact at c occurs at
t. Until that contact particle \(c+1\) is at i, then at \(i-1\).
Thus the active prefix through i reveals the contact, with no
need to inspect any rank farther right. The incoming word at
\(i-1\) has at least h extra ticks on each side, so it supplies
the actual opening key even for \(r=0\).

For each such history the prefix before i at \(t-1\) is known.
The B alternatives therefore specify at most B distinct rows
of the first m particles there, since \(m-c\le d-1\).
Those rows are distinct within I. Each charged occurrence
already supplies a start and hence at most one close for this
fixed c and i by the same marker. Summing over i and dividing
by k for the shifts gives at most \(nBN(2k)/k\le 2BP_0\)
closes per c plus the possible initial tick of I. In particular
the extra prediction is used only at the marked opening, never
recursively at all the sites.

The bound on each piece between gap changes uses only
\(C_0(k)\le P_0k\). The [same duration recurrence](rank-prefix-duration.md#paying-once-for-a-group-of-d-cuts)
now proves (2). The bound is conditional. In particular, even
a highly predictable profile at one site need not specify the
positions beyond that site.

## Counting alternatives on a complete lap

The [literal census](rank_window_transfer.py) groups **all**
sources longer than R, including those at the last site and
any exceptions. It uses just site, prefix mass, the preceding
R ordinary letters \(W_{i-1}\) in inverse time and opening
phase modulo four. This upper bounds B for any finer opening
keys with these fields and any \(U>R\) on this lap. Count
each distinct list once per key. These data only test the list
condition, independently of the short and long profile tests.

| n | R | Sources | Keys | d | Lists | Keys with multiple lists | Maximum |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 69 | 276 | 3504 | 862 | 4 | 864 | 2 | 2 |
| 69 | 276 | 3504 | 862 | 8 | 1009 | 51 | 29 |
| 69 | 276 | 3504 | 862 | 16 | 2841 | 92 | 463 |
| 69 | 276 | 3504 | 862 | 69 | 3347 | 104 | 548 |
| 69 | 1104 | 340 | 286 | 4 | 286 | 0 | 1 |
| 69 | 1104 | 340 | 286 | 8 | 296 | 10 | 2 |
| 69 | 1104 | 340 | 286 | 69 | 302 | 16 | 2 |
| 69 | 4096 | 78 | 78 | 69 | 78 | 0 | 1 |

At radius 4096 there are no repeated keys, so the last line
does not test agreement across different openings. At radius
1104 sixteen keys admit two distinct **entire suffix rows**.
The [checks](rank_window_transfer_tests.py) compare the lists
to direct occupancy histories and locate marked closes using
only the active site prefix through width 19.

    python3 rank_window_transfer.py 69 1200000 4 276 1104 4096
    python3 -m unittest rank_window_transfer_tests

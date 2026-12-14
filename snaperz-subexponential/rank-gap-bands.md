# Paying once per band of particle counts

[Gap descent](rank-gap-descent.md) uses the worst prefix count in
a single free interval. We can restrict the test to **long witnesses**
and to prefixes **nearly as wide as their enclosing interval of
particles**. Each band of widths enters the product only once.
Sparse bands and dense bands need no common bound.

The proof follows one [contact endpoint](rank-merge.md) towards
larger groups. Keep its original starting time throughout. This
allows an early change of the left endpoint to be paid for just once,
even if it follows many expansions to the right.

## Local quantities

Take \(n\ge2\), a band size \(1\le d\le n\), and a time threshold
\[
                        S\ge\operatorname{Cat}(d-1).
\]
Use the \(K=\lceil n/d\rceil\) bands
\(D_i=((i-1)d,id]\cap[1,n]\), \(1\le i\le K\). Call an endpoint
long if it has **some** witness of duration at least S. Write
\(N_i\) for the number of distinct long rows of widths in \(D_i\),
pooling over the lap.

For each i, take cuts \(0\le c<h\le n\) with \(h-c\in D_i\).
Take one interval of outputs on which both c and h stay free,
with cuts zero and n always free. In this rectangle count the
distinct long endpoints of prefixes \(c+1,\ldots,b\) satisfying

* \(b\le h\) and \(b-c\in D_i\),
* the witness of length at least S lies in this interval.

Each such witness still requires cut b free if present. Let
\(B_i\) be the largest of these separate counts, or zero. It is
enough to use maximal intervals. The choice of left cut and the
right edge of an interval can differ between bands.

For a separate count Q use one such rectangle, allow **every**
duration but require the endpoint to use the **entire** range
of particles of the rectangle. Take the maximum over rectangles
of every width. In particular Q covers all full-width endpoints
on the packed lap. In terms of the same scanner Q is the maximum
of the band counts at \(d=S=1\).

**Theorem.** With J the global endpoint count,
\[
\begin{aligned}
 N_K &\le B_K,\\
 N_i &\le d B_i\sum_{j>i}(j-i+1)N_j,\\
 1+J &\le \big(1+n^2 Q(1+n^2(S-1))\big)
          \left(1+\sum_{i=1}^K N_i\right),\\
 \sum_{i=1}^K N_i
     &\le 2^{K-1} B_K \prod_{i<K}(1+d B_i).
\end{aligned}                                                    \tag{1}
\]
In particular the [merge counter](rank-merge.md) takes
subexponential bit work from n alone if for some \(d\to\infty\)
\[
 \log S+\log(1+Q)+\sum_{i=1}^K\log(1+B_i)=o(n).              \tag{2}
\]
The remaining terms are \(O(\log n+(n/d)\log(d+1))=o(n)\).
This only needs the **average** log count per band to be \(o(d)\).
No test parameter, table or bound is an input to the counter.
Condition (2) is unproved. Conversely if J is subexponential, take
\(d=o(n)\) growing faster than \(\log(1+J)\) and
\(S=\operatorname{Cat}(d-1)\). Then (2) holds.

## Growing the witness

Choose an occurrence and a witness \([s,t]\) for a row y in J.
In the union of contacts over that interval its particle range is
a whole component. Wait until the first contact at either exterior
and grow to the component containing it in the union from **the
same s** through this new time. This gives another endpoint.
At least one previously free exterior first meets on the final
tick and both new exteriors are free throughout. Repeat. Every
cut meets at the packed return so full width is attained.

Suppose the left cut changes from c to a at time u. Throughout
\([s,u-1]\) cut c was free and it closes at u. The block
\(a+1,\ldots,c\) has all its internal contacts in \([s,u]\)
and cut a is free there. For \(u>s\), the
[short block argument](rank-prefix-duration.md#a-short-block-at-a-closing-cut)
gives
\[
                  u-s+1\le\operatorname{Cat}(c-a).            \tag{3}
\]
The first position is fixed, the normalized rows are Catalan and
the last particle advances to a new maximum on the close, ruling
out a repeated row of this autonomous block.

In particular on a chain starting with a long witness, **every
increase within a band keeps the left cut fixed**. Indeed a change
would give \(c-a<d\) and \(u-s+1>S\), contrary to (3).
In the top band the chain therefore starts at cut zero, since
it ultimately reaches full width. This proves \(N_K\le B_K\).

## Charging the first exit from a band

Fix a long row in band i below K. Just before the first exit from
that band let the range have width r. Let the next endpoint z,
at time u, have width w in band j above i. Specify only z and
the offset of the **first** of the r particles within z.

Over \([s,u-1]\) the r particles have free exteriors. All earlier
rows from this chain in band i are prefixes of those r particles
with their complete long witnesses in that interval, by (3).
Thus the original row belongs to the local set defining \(B_i\).

The same charge works **over all occurrences** of the specified
data. Choose one realization with the longest interval
\([s,u-1]\). The isolated inverse sweep on z determines the
entire preceding history back through s. Every shorter realization
gives exactly the corresponding suffix, since the exteriors of z
stay free throughout its witness. Its r can only decrease. Indeed
just before the exit, the r particles form the connected component
of the indicated first particle in the union of contacts over that
suffix. Intentionally omitting older contacts can only shrink this
component. Hence all the charged original rows belong to one
physical rectangle of the longest realization. There is no cost
for different durations, alignments or choices of r.

For fixed z there are at most
\(w-(i-1)d\le (j-i+1)d\) offsets. This proves the second inequality
of (1). For the product put \(L_i=2^i N_i\). Since
\(j-i+1\le2^{j-i}\), we have
\(L_i\le d B_i\sum_{j>i}L_j\). Bound the successive suffix
sums and use \(\sum_i N_i\le\frac12\sum_i L_i\).

## Accounting for all short witnesses together

Follow an occurrence with a short witness until the first
witness of length at least S or until full width. If there is
no long witness on the chain, the final row is one of at most
Q full-width rows. Otherwise let z at u be the first long one.
The wait up to u might be arbitrarily long. We cannot simply
charge an offset below S to z.

Instead specify the range of the **last short row** within z.
There are at most \(n^2\) choices. The same longest-realization
argument, now keeping the width as well, puts every possible
last short row for these data in one rectangle ending just
before u. It uses that rectangle's
entire width. Thus over all chains there are at most
\[
               Q\left(1+n^2\sum_i N_i\right)
\]
possibilities for the last short row, including chains ending
short at full width. Earlier rows can all be read from it.
Indeed the common starting time s puts the original endpoint
fewer than S outputs before this row. Give its offset and rank
range, undo the isolated sweeps and restrict. The row at offset
zero is the last short row itself. This costs at most
\(1+n^2(S-1)\) choices in total. Add the long rows to obtain
(1). In particular Q is paid only once, regardless of how many
bands a chain crosses.

Only full-range endpoints with **some** witness shorter than S
in the rectangle were needed for this use of Q. One can also
measure Q up to a polynomial by greedy disjoint covers. Restrict
the rectangle to at most one isolated lap to avoid repeated
rows. If the rectangle contains more than a lap, use the whole
isolated cycle and include a possible extra mark at the seam.
Every qualifying interval contains a greedy mark or crosses the
seam. Each such mark can be followed by at most one first hit
per internal cut. This is the [packing argument](rank-prefix-excursions.md#packing-and-hitting)
on one rectangle.

## A period bound using only the times at the root

Keep any \(S\ge1\) for this part. The Catalan lower bound on S
is unnecessary here. Use the same maximal rectangles but only
with c equal to zero. Replace the count of distinct rows by
the number of **different completion ticks**. Simultaneous
qualifying endpoints in the band cost one tick. Let the resulting
maxima be \(R_i\) and \(Q_0\) in place of \(B_i\) and Q.

In a single gap of cut h the first h positions are distinct,
since their [autonomous excursion](rank-prefix-excursions.md)
ends by hitting a new height. When \(h=n\) use the first return.
In particular \(Q_0\le Q\). The counts \(R_i\) can be larger
or smaller than \(B_i\).

Let \(T_i\) count the ticks in the entire lap having at least
one long prefix endpoint in band i, and \(T=\sum_i T_i\). Then
\[
 1+T\le\prod_{i=1}^K(1+R_i),\qquad
 p\le T+(S-1)Q_0\big(1+(n-1)T\big).                        \tag{4}
\]
Indeed \(T_K\le R_K\). For any time in \(T_i\) below the top
band choose one long prefix witness. Follow the same growth
rule to the first exit, now charging just the exit time u.
For fixed i and u choose the earliest starting time s among
the charged witnesses. The first component on \([s,u-1]\)
has width r in band i. Every shorter realization at u has
its pre-exit prefix contained in this one. Thus at most \(R_i\)
distinct marked ticks in band i use u. This proves
\(T_i\le R_i\sum_{j>i}T_j\) and hence the product.

Every output has a prefix endpoint with a one-tick witness,
since the first two particles always make contact. Start
growing at this tick. When \(S=1\) it already contributes to T.
Otherwise charge the time of the last short witness. If this
has full width, there are at most \(Q_0\) possible times.
Otherwise give its width r and the time of the first long
witness. In the gap at r just before that time there are at
most \(Q_0\) choices for this last short completion. At most
\(S-1\) original ticks can use each choice. This proves (4).

Consequently \(\log S+\log(1+Q_0)+\sum_i\log(1+R_i)=o(n)\)
suffices for subexponential work even by direct sweeps.
There is no loss for an empty band. One may partition the
widths into **arbitrary** consecutive intervals instead of
using a common d in this proof. For the merge bound (1) the
same extension works with d the largest band size, retaining
the Catalan lower bound. Unlike the [path bound](rank-gap-root.md),
(4) needs no estimate for the root alphabet or for path depths.

## Reproducing the maxima

The [scanner](rank_merge_measure.cpp) accepts a band size and
minimum witness length. Each output row gives the lower and
upper width, \(B_i\), the two cuts and inclusive interval
attaining it, then \(R_i\) independently. The header includes
the count at full width without a length restriction.
Use the maximum over bands at unit size and unit length for Q
and \(Q_0\).

    g++ -O3 -std=c++17 rank_merge_measure.cpp -o /tmp/snaperz-bands
    /tmp/snaperz-bands 69 --bands 1 1
    /tmp/snaperz-bands 69 --bands 8 429
    /tmp/snaperz-bands 69 --bands 12 58786
    python3 -m unittest rank_gap_band_tests rank_gap_descent_tests test_rank_merge

At time t use the [endpoint stack](rank-prefix-reach.md#measurement).
For an event on \(c+1,\ldots,b\) let L be the minimum internal
last contact through t, P the corresponding minimum through
\(t-1\), and \(z_a\) the last contact at a through t.
Containment in the rectangle with right edge h is equivalent to
\[
                 \max(P,z_c,z_b,z_h)\le\min(L-1,t-S).
\]
Indeed the left side is the earliest possible time **before**
the witness and the right side is the latest. Wait for the
end of the sweep to inspect \(z_h\). Try at most d possible h
in the band. Reset a rectangle's table lazily when the last
contact at either exterior changes. The implementation uses
a literal lap and exact string keys. This scan is for measuring
the bounds only.

Both columns below use \(S=\operatorname{Cat}(d-1)\) with d
given in the heading. The lists are in increasing width order.

| n | Q | \(B_i\), d=8 | \(B_i\), d=12 |
|---:|---:|---|---|
| 35 | 386 | 0, 0, 3, 28, 247 | 0, 0, 0 |
| 47 | 9302 | 0, 5, 15, 91, 143, 31945 | 0, 0, 0, 64 |
| 50 | 333 | 0, 0, 3, 16, 132, 97, 83 | 0, 0, 0, 1, 2 |
| 66 | 10567 | 0, 0, 5, 42, 142, 495, 1180, 2861, 6936 | 0, 0, 0, 1, 12, 247 |
| 69 | 483 | 0, 0, 3, 16, 132, 97, 77, 34, 132 | 0, 0, 0, 1, 2, 6 |

At width 69, Q occurs on particles 37 through 66, with 483
distinct full-range endpoints on outputs 675236 through 681108.
The entire packed lap has just 85 full-width endpoints. At width
66 in the last band of size 12 the number of root ticks is 276
versus 247 distinct rows. At width 47 in the second band of size
eight the five rows come from cuts 30 and 46, with no qualifying
root tick. The small maxima at size 12 come with a cost of
58786 in the time threshold. These measurements do not give
growth estimates.

The [tests](rank_gap_band_tests.py) compare the tables to literal
witness enumeration through width 18. Through width 17 they
group promoted rows using only the offset and band, check the
inverse reconstruction, test the short charge across long waits
and verify the root recursion against all prefix completions.

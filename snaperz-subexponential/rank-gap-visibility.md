# How much of one gap is visible from its head?

Take a single [free interval](rank-gap-descent.md) I at cut c,
including the whole linear lap at \(c=0\). Use ordinary outputs.
Keep just particles \(c+1,\ldots,n\), with their fixed first
position translated to zero. Write \(D=|I|\). No window in this
note wraps. None of the comparisons pools different gaps.

On each window join adjacent particles if their distance is at most
one on some output. Record only the **first** component, including
a singleton if necessary, by its normalized last row. Let \(C_I(k)\)
count distinct records on windows of length k and put
\[
        F_I=\max_{1\le k\le D} C_I(k)/k .
\]
For \(A_I=|\mathcal E(I)|\), counting the prefix endpoints
with witnesses in I, one has
\[
           F_I\le 1+A_I,\qquad A_I\le 18 n^3 F_I .          \tag{1}
\]
In particular a uniform subexponential bound on the **individual**
ratios \(F_I\) is equivalent to one on the [merge count](rank-merge.md)
J by [gap descent](rank-gap-descent.md). It suffices to do this
above any subexponential minimum gap length, since \(F_I\le D\).

## The ends of a finite interval

A record determines its entire component history by
[isolated reversal](rank-window.md#what-one-row-specifies).
It specifies the record on every subwindow by restricting the
history and taking the first component again. If its width exceeds
one, the first tick of coverage gives an endpoint counted by
\(A_I\). That row and an offset in the window recover the record.
This proves \(C_I(k)\le 1+kA_I\).

Conversely give each distinct endpoint a witness of duration
\(d\in[k,2k)\) for dyadic k, ending at t. Mark an internal cut a
which first made contact at t in the witness. If
\([t-4k+1,t+k-1]\subseteq I\), use all k windows of length \(4k\)
ending at \(t+r,\ 0\le r<k\). The record includes the entire
witnessing prefix. In the last k outputs its first contact at a
locates t and hence r. Read the indicated prefix width there.
So at most \(n^2 C_I(4k)/k\) endpoints have such witnesses,
taking the term as zero when \(4k>D\).

For each fixed a the possible times t are separated by at least k
because the preceding \(k-1\) outputs are free at a. The excluded
left and right strips contain at most four and one such times
respectively. This adds at most \(5n^2\) rows per scale including
the choice of prefix width. Sum over at most \(2n\) scales using
\(D\le p<4^n\) and \(F_I\ge1\). This proves (1).

## A sufficient observation

Read only the size of the first pile of the retained suffix at
each tick of I. Write \(d_I(k)\) for its number of different
length-k factors, zero past D, and \(H_I=\max_k d_I(k)/k\).
The record includes this pile at every tick so \(H_I\le F_I\).
Augment each head letter by the tick modulo q.

For a **margin** R require that any two equal augmented words in I
give equal records after trimming R ticks on each side. Empty
interiors always agree. This is a condition on actual occurrences,
with no algorithm needed to predict the records. Then
\[
                C_I(k)\le q\,d_I(k+2R)+2R .                   \tag{2}
\]
Indeed at most \(2R\) starts lack the extension, and otherwise
the augmented word on that extension suffices.

The following version tolerates errors. Sort the suffixes of the
augmented word. For an adjacent pair let L be the length of its
longest common prefix. Call the pair bad if the records disagree
after trimming R on both sides of that common prefix. For each k
count only bad pairs with \(L\ge k+2R\), giving \(B_R(k)\). Then
\[
 C_I(k)/k\le q H_I(1+2R/k)+2R/k+B_R(k)/k .                    \tag{3}
\]
Equal length-\((k+2R)\) words occur in a contiguous group. Every
good edge of this group forces agreement on the desired interior
by restriction from L. Removing the bad edges leaves at most one
plus their number of constant groups. This proves (3). It even
suffices to count edges failing on just the first \(k+2R\) ticks.

Thus one can choose q and R **separately for every gap and every
target scale**, requiring only \(H_I,q,1+R/k,1+B_R(k)/k\) to be
uniformly subexponential. In particular very long matches need
not be unambiguous through a fixed distance from their ends.
The bounds do not pay for the number of gaps or require a common
clock or decoder. There is no proof of the required growth.

## Computing the exact uniform margin

The [scanner](rank_gap_visibility.cpp) minimizes the single R for
all k in a gap at fixed q with no errors. By the contiguous group
argument it suffices to test each adjacent pair at its full L.
The maximum of the minimum margins of these pairs is exact.

Use zero-based offsets within I. For matched starts i and j choose
the central offset \(\lfloor(L-1)/2\rfloor\) and find the first
particle h at which the two central rows differ, using the original
one-based ranks. If there is none the answer is zero. Indeed the
entire suffix evolves autonomously inside I, with standard
invertible sweeps after padding with trailing zeros.

For a nonempty trimmed interior, equality of records is equivalent
to some cut \(c<a<h\) staying free throughout **both** interiors.
Necessity follows by taking the right exterior of the equal first
components, which cannot contain h. For sufficiency, the central
positions through a agree, so the two isolated prefixes through a
have identical histories, even if they split further inside.
The center is present in every nonempty symmetric trim.

For an occurrence starting at i let u and v be the nearest contacts
at a on or before and on or after its center, respectively, using
\(-1,D\) if absent. To avoid both requires at least
\[
                \max(0,u-i+1,i+L-v)
\]
ticks on each side. Maximize over i and j, then minimize over
the eligible cuts and the default \(\lceil L/2\rceil\) for the
empty interior. Two scans per cut suffice for all nearest contacts.
With [suffix sorting](local_history_measure.h) this costs \(O(nD)\)
word operations per gap, \(O(n^2p)\) for the entire census and
\(O(np)\) storage including the lap. This is a diagnostic on a
literal lap. The counting algorithm in (1) never runs this scan.

## Measurements

Use the full lap and all genuine gaps of length at least 128.
The head ratio column ignores phase. Match is the longest
repeated augmented word on the full lap. The final column is the
maximum margin across the genuine gaps.

| n | q | Full head ratio | Match | Full margin | Other margin |
|---:|---:|---:|---:|---:|---:|
| 35 | 1 | 120347/1879 | 27679 | 13612 | 214 |
| 35 | 4 | 120347/1879 | 15012 | 1425 | 66 |
| 50 | 1 | 315616/3283 | 57350 | 4227 | 1872 |
| 50 | 4 | 315616/3283 | 57350 | 2801 | 1863 |
| 69 | 1 | 502095/3289 | 439792 | 73136 | 35608 |
| 69 | 4 | 502095/3289 | 57350 | 4227 | 1863 |

At width 69, cut 48, starting at output 1905 the gap lasts
71223 ticks and has head ratio four. Going from q equal to one
to four reduces the longest match only from 71217 to 71211,
yet the necessary margin falls from 35608 to **one**. Choosing
the best modulus from 1 through 8 separately in each of the 4644
genuine gaps gives margin zero in 1878 gaps. The worst still
requires 1844, attained at cut 30 in a gap of duration 3757.
The full lap still needs 4227. Long repetition alone is therefore
a poor proxy for lost information.

    g++ -O3 -std=c++17 rank_gap_visibility.cpp -o /tmp/snaperz-visibility
    /tmp/snaperz-visibility 69 1200000 128 4
    python3 -m unittest rank_gap_visibility_tests

The [tests](rank_gap_visibility_tests.py) compare all matching
subintervals directly through width 14 and check the highly
periodic width-19 example at cut 16.

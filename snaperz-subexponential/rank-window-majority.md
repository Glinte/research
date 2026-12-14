# One majority row per adjacent pair of time blocks

There is a test for subexponential [merge counting](rank-merge.md)
that uses a fixed grid of **exponentially long** time blocks.
In any one isolated rectangle, read at most one row on each pair of
consecutive blocks. Count different rows without any normalization
by the time scale. Intervals starting at different times can have
different sets.

Put \(w_i=\lfloor n/2^i\rfloor\) and use the particle counts
\[
                        w_{i+1}<b\le w_i
\]
as band i, omitting singletons. Take one interval of ordinary outputs
within the first packed lap, and a range of at most \(w_i\) particles
whose exterior cuts are free on that interval. Call this a rectangle.
Either missing exterior is always free.

For an integer K use the global blocks of K outputs starting at
\(1,K+1,2K+1,\ldots\). For each pair of adjacent whole blocks
contained in the interval, join particles across every cut that
has contact somewhere on those \(2K\) outputs. If a resulting
component has more than \(w_{i+1}\) particles it is unique, since
it occupies more than half the rectangle. Require at least two
particles. Record its normalized row at the **first** tick of
the pair by which all of its internal cuts have met. Otherwise
record nothing.

Let \(A_i(K)\) be the maximum number of distinct rows recorded
in a **single** such rectangle. The maximum over maximal time
intervals suffices since the time grid is fixed. Each record is
a real endpoint, so \(A_i(K)\le J\).

**Theorem.** The following are equivalent.

* \(J=\exp(o(n))\).
* For every fixed \(i\ge0\) and every fixed rational \(0<\alpha\le2\),
  \[
               \log(1+A_i(2^{\lceil\alpha n\rceil}))=o(n).
  \]

In particular an exponential merge count would force exponential
diversity in **one rectangle**, on a subsequence at a fixed
positive fraction of the full width and a fixed exponential time
scale. The input to the counter remains just n. Neither this test
nor the [prefix tests](rank-gap-finite.md) have a general growth
proof.

## Replaying shorter witnesses on one grid

In one rectangle count endpoint rows of widths in band i whose
entire witness lies inside. First restrict to witnesses of
duration d satisfying \(K/R\le d\le K\) for some \(R\ge1\).
Their number is at most
\[
                n^2(2+4R)(1+A_i(K)).                       \tag{1}
\]

Start the pair at the beginning of the global block containing
the first witness tick. It contains the whole witness. If the
pair fits in the rectangle, the recorded component includes the
witness range. Its isolated orbit, aligned with the marked row at
time zero, recovers the history of this component on the pair
by [forward and inverse sweeps](rank-window.md#what-one-row-specifies).
The end of the witness lies at a signed offset of magnitude less
than \(2K\). We do not have to pay for all these offsets.

Choose an internal cut j of the witness range making its first
contact at that end. In the reconstructed orbit the contact there
has at least \(d-1\) preceding free ticks at j. Thus all possible
offsets at this j for **all occurrences of the same record** are
separated by at least \(K/R\). There are at most \(1+4R\).
For a fixed offset and j, the possible ranges are nested since
each is the component containing j in the contact union from the
chosen witness start. There are fewer than n choices. This charges
at most \(n^2(1+4R)\) endpoints to the record.

If the pair fails to fit, the witness end lies within \(2K\)
outputs of an end of the rectangle. Indeed the pair extends
past one of its boundaries and contains the witness. Apply
the same separation and nesting directly to these two strips.
On a given absolute cut j each strip has at most \(1+2R\)
possible ends. Together these add at most \(n^2(2+4R)\)
endpoints, proving (1).

## Move to a wider band

Let \(N_i\) be the number of distinct endpoints in this band over
the entire lap. Let \(G_i\) be the largest count in just one
rectangle of width at most \(w_i\), with no duration restriction.
Then
\[
            N_0\le G_0,\qquad
            N_i\le nG_i\sum_{j<i}N_j \quad(i>0).             \tag{2}
\]
This is a two-sided variant of the
[band exit argument](rank-gap-bands.md#charging-the-first-exit-from-a-band).
There is no requirement that the left boundary stay fixed during
growth.

For any witness in band i with \(i>0\), keep its starting time s.
Grow its component by taking all contacts since s until the first
output u when the component exceeds \(w_i\). The packed return
guarantees this happens. Its normalized row z at u is an endpoint
in a wider band. Record z and the offset of one particle in the
original range within z, for instance the first.

For fixed data choose a realization maximizing \(u-s\).
Immediately before the exit, the component containing the chosen
particle on \([s,u-1]\) has width at most \(w_i\). It forms a
single rectangle with that interval. Every shorter realization
aligns with a suffix of the longest one by the isolated inverse
on z. Its pre-exit component can only shrink, since fewer contacts
can have occurred on a suffix. The original witness lies wholly
inside that component and the aligned interval. All its exterior
requirements persist, including at a boundary of z since that
boundary stays free. Thus at most \(G_i\) different original
rows use the same data. The n choices of particle offset give (2).

## Only fixed fractions of width and time exponent

Fix a positive integer L. Use the \(2L\) block sizes
\(K_q=2^{\lceil qn/L\rceil}\), \(1\le q\le 2L\). For every duration
\(d\le p<4^n\) the first size at least d is at most
\(R d\) for \(R=2^{\lceil n/L\rceil}\). Summing (1)
over these sizes gives
\[
 G_i\le 2Ln^2(2+4R)\left(1+\max_{1\le q\le2L} A_i(K_q)\right).
\]
For every fixed depth m and sufficiently large n, (2) now gives
\[
           1+J \ \le\ 4^{w_m+1}
                   +\prod_{i=0}^{m-1}(1+nG_i).
\]
Indeed the omitted widths have fewer than \(4^{w_m+1}\) possible
Catalan rows in total. Under the proposed hypothesis there are
only finitely many estimates needed for fixed m and L, so
\[
 \limsup_{n\to\infty}\frac{\log_2(1+J)}n
            \le\max(2^{1-m},m/L).
\]
Take m large and then L large. The other direction follows from
\(A_i(K)\le J\). This proves the equivalence. In particular only
one fixed scale and width band need exhibit a failure, even if
the scale at which a direct sliding-window maximum occurs varies
irregularly.

## Measurement

The [scanner](rank_window_measure.cpp) stores just two blocks of
first-contact times and rows, plus dictionaries of distinct records.
For each maximal component take the latest among its internal
first-contact times. The enclosing ranges in the same band must
have exterior cuts untouched in the pair. For each such range
the latest of the two exterior contact times identifies the
current free interval. Reset that dictionary when its interval
changes.

Here are the maxima at width 69. The columns give the permitted
particle counts of the recorded component. The maximizing
rectangles need not coincide across columns or block lengths.

| K | 35–69 | 18–34 | 9–17 | 5–8 | 3–4 | 2 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2766 | 1126 | 138 | 18 | 5 | 2 |
| 4 | 9174 | 1033 | 56 | 9 | 3 | 1 |
| 16 | 7915 | 305 | 27 | 9 | 3 | 1 |
| 64 | 3748 | 147 | 27 | 9 | 3 | 1 |
| 256 | 1774 | 28 | 27 | 9 | 3 | 1 |
| 1024 | 613 | 10 | 27 | 3 | 3 | 1 |
| 4096 | 192 | 2 | 19 | 3 | 3 | 1 |
| 16384 | 49 | 2 | 4 | 2 | 1 | 1 |
| 65536 | 13 | 0 | 2 | 2 | 0 | 1 |

The [tests](rank_window_majority_tests.py) compare the table with
direct enumeration through width 18. They check replay with both
signs of the offset and alignment of shorter pre-exit components
inside longest ones through width 16.

    g++ -std=c++17 -O3 rank_window_measure.cpp -o /tmp/snaperz-majority
    /tmp/snaperz-majority 69 --majority 1024
    python3 -m unittest rank_window_majority_tests rank_window_tests

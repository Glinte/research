# Covering sampled prefixes by short arcs on isolated orbits

For a fixed grid of exponentially spaced times it suffices to
sample the **first** connected group and store a representative
somewhere nearby on its own isolated orbit. Neither the sampled
positions of the other groups nor the displacement from the
representative is needed in the count.

Use one output interval I with fixed first particle. This can
be the whole packed lap, the particles to the right of a free
cut during one gap, or one of the normalized intervals in the
[finite prefix recursion](rank-gap-finite.md). Let \(F(I)\)
count distinct prefix endpoints with their witnesses in I.
Use the same [pairs of adjacent blocks](rank-window-majority.md)
of K outputs, keeping only pairs contained in I. The grid origin
can be chosen independently for each interval and K.

For every pair join adjacent particles that meet somewhere on
its outputs. Keep the first component if it has at least two
particles. Read its normalized row at the **last** output of
the pair. Let \(B(I,K)\) be the smallest number of centers
needed so that every sampled row occurs within K ordinary sweeps
in either direction from some center on its own isolated orbit.
Centers are arbitrary rows, even outside the observed interval.
They are chosen separately for each I and K.

**Theorem.** For any fixed positive integer L set
\(K_q=2^{\lceil qn/L\rceil}\), \(1\le q\le 2L\), and
\(R=2^{\lceil n/L\rceil}\). On intervals of length at most
\(4^n\) and widths at most n,
\[
 B(I,K)\le F(I),\qquad
 F(I)\le 2Ln^2(2+4R)\big(1+\max_q B(I,K_q)\big).             \tag{1}
\]
In particular for **any family of these intervals**, the maximum
prefix count is subexponential if and only if the maximum cover
count is subexponential at \(K=2^{\lceil\alpha n\rceil}\)
for each fixed rational \(0<\alpha\le2\). The family may have
exponentially many members.

## The offset is free in the growth estimate

For the first inequality take the row at first completion in
each pair. This is a prefix endpoint. Starting from the same
endpoint on the isolated orbit, every possible final sample is
between zero and \(2K-1\) steps ahead. One center K steps ahead
covers all of them.

For the converse take an endpoint with witness duration d.
Choose the first \(K_q\ge d\), so \(d\ge K_q/R\). Write
\(K=K_q\). The block containing the start and the next block
contain the whole witness. If this pair fits in I, its first
component includes the requested prefix. Its normalized positions
on the pair agree with the orbit of the sample. This uses the
[isolated reversal](rank-window.md#what-one-row-specifies) for
the same reason as in the majority proof.

Relative to a covering center, the witness end lies at an
integer offset in \([-3K,K]\). Some internal cut j makes its
first contact of the witness there. Thus for this cut on this
orbit the possible offsets are separated by at least \(K/R\)
ticks, even across different sampled pairs and revolutions.
There are at most \(1+4R\) options. Give j and the prefix width
as well. The resulting isolated row restricted to that prefix
recovers the endpoint. If the pair crosses an interval boundary
the end lies in one of two strips of length \(2K\), contributing
at most \(n^2(2+4R)\) by the same separation. Sum over q to
obtain (1). For the asymptotic statement let L grow **after**
taking the upper limit of the logarithm divided by n.

The argument also works if a center lies up to \(C K\) ticks
from its samples, with \(1\le C=\exp(o(n))\). Replace the
offset interval by \([-(C+2)K,CK]\). For example a bound on
the number of possible rows at a low visit in this neighborhood
suffices without encoding the time of the visit.

## Three applications

* On the original lap alone this characterizes subexponential
  size of the [productive graph](rank-gap-leaves.md) since
  \(F(I)=J_0\). Finding this graph efficiently still needs a
  way to answer the [index queries](rank-gap-extract.md).
* Include every genuine gap separately. By
  [gap descent](rank-gap-descent.md) the same test now characterizes
  subexponential J and suffices for exact counting from n alone.
* It is enough to use just the intervals selected by the
  [finite recursion](rank-gap-finite.md). For each **fixed**
  depth i and **fixed** rational exponent \(\alpha>0\), bound
  the maximum cover count over the intervals at that depth.
  There is no joint growth requirement as the depth increases.
  This version too is equivalent to subexponential J by (1)
  and the fixed-depth theorem.

One can also replace the majority records in
[the width band test](rank-window-majority.md) by these arc covers
of the final majority rows. The very same displacement interval
applies. For ranges away from the first particle the width
descriptor uses the nesting of ranges at j instead of a fixed
left edge. No general estimate of these covering numbers on
packed laps is known.

## Exact diagnostic

The [program](rank_window_arcs.py) accepts a stream of normalized
rows and block sizes. It keeps two contact unions per scale.
The first missing cut in their combined mask gives the width
at the end of the pair. For the covering step, start at each
distinct sampled row and step forward by at most \(2K\) until
the next sample. The isolated dynamics are invertible, so these
links form paths and cycles. A gap exceeding \(2K\) separates
the covering problems when the orbit is cut there. Every allowed
arc is a closed interval of diameter \(2K\) in orbit time.

On a path greedily start at the first uncovered point. Moving an
interval to start there never loses a required uncovered point.
On a cycle some optimal interval can be slid to start at a
sample, by moving its left end to the first sample it covers.
Try each such origin and cover the doubled list until one
revolution is complete. For that origin an optimal solution can
be made nonwrapping relative to the chosen start. Indeed the
wrapped part of another interval is contained in the interval
starting at the origin. Binary powers of the greedy successor
evaluate all origins in \(O(m\log(m+1))\) operations for m
samples on the cycle. This diagnostic can still scan an entire
lap and long isolated arcs.

These are root prefix counts at width 69. The middle column
uses the actual final rows, which need not be first-completion
records and may exceed the endpoint count at an individual scale.

| K | Distinct final rows | Minimum centers |
|---:|---:|---:|
| 1 | 2933 | 1538 |
| 4 | 4264 | 1810 |
| 16 | 9349 | 2884 |
| 64 | 6186 | 1964 |
| 256 | 4386 | 1094 |
| 1024 | 1097 | 302 |
| 4096 | 273 | 77 |
| 16384 | 67 | 22 |
| 65536 | 16 | 7 |

The [tests](rank_window_arcs_tests.py) check every subset of
circles up to nine positions against exhaustive set cover, compare
whole-orbit decompositions with exact optima and verify samples
and the first inequality through width 19.

    python3 rank_window_arcs.py 69 1 4 16 64 256 1024 4096 16384 65536
    python3 -m unittest rank_window_arcs_tests

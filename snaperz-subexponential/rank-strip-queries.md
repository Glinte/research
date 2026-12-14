# Counting with clipped powers of connected strips

Let M count the [productive types](rank-gap-root.md) on the ordinary
packed lap. There is a reduction from the packed count to the following
operation on isolated strips. It uses no supplied graph or period.

Given a Catalan row x of r particles starting at site zero, a binary
horizon T and an integer height \(h>x_r\), return
\[
  (s,A^s x),\qquad
  s=\min(\{T\}\cup\{t>0:(A^t x)_r\ge h\}).
\]
Here A is the ordinary [rank sweep](facilitated-sweep.md).
One may clamp h to r. This includes arbitrary powers when the
height is unreachable.

**Theorem.** From n alone the [counter](rank_strip_queries.py)
takes \(\operatorname{poly}(n)(1+M)\) calls and that much outside
bit work to compute the packed period, midpoint bit and pulse count.
It then takes polynomially many calls and outside bit operations per
random access to a packed row. Every call satisfies the following.

* \(1\le r\le n-2\). The strip, translated back, occurs on the
  actual lap from the input through output s. Its left exterior
  stays free and its right exterior, if present, is free except
  possibly on the hitting output.
* For some \(2\le c\le n-r\), cut c stays free over **T** successive
  outputs after all lower cuts have met within its free gap. The
  rows through c are pairwise distinct over this whole interval.

In particular this works with a procedure giving just the final
row and elapsed time. The caller handles all contact masks,
including on queries cut short by an earlier contact far to the
left. Compared with [predicting tail words](rank-gap-queries.md),
the price is a new algorithmic question about isolated orbits.
An arbitrary power alone does not supply the first hit.

## Prefix covers with one external height

Use [cuts](rank-cover.md) between ranks, with contact at distance
zero or one. In a free gap at c, rank \(c+1\) stays at a fixed
site q. The first contact occurs exactly when the isolated left
last position reaches \(q-1\). It advances unblocked on that tick,
since before the tick it is at most \(q-2\). Thus the left rows
are distinct up to the hit, which is finite since every cut meets
at the packed return.

A cover key consists of an absolute prefix row x of width w and
an external height g. At a proper prefix the exterior cut is free
and the right head is at \(g+1\). For the whole row set \(g=n\).
Run until the first positive output by which all internal cuts
have met since the input, or the first hit of g, whichever comes
first. Include the stopping output.

After one explicit sweep keep the mask of contacts seen on the
outputs so far. If more work remains, let c be the first unseen
cut. Cut one always meets so \(c\ge2\). Let q be the current
position of rank \(c+1\).

1. On the first c ranks, chain covers with height \(q-1\)
   through the first hit. Call its duration \(\tau\).
   This entire calculation is genuine **even if g is reached
   earlier**. Higher contacts cannot move rank \(c+1\) before
   its first contact with c, or prevent that contact.
2. On ranks \(c+1,\ldots,w\), use the suffix procedure below
   with limit \(\tau-1\) and height g. If g is hit, read the
   left chain at that elapsed time and return the combined row.
3. Otherwise undo one isolated sweep on the final left row
   to get the input to the contact. Join it to the suffix output
   and sweep once. This handles simultaneous hits. Add the suffix
   contact mask and all final contacts to the saved mask.
   The first unseen cut strictly increases if work remains.

Every new cover input except the packed root is a
[prefix endpoint](rank-prefix-reach.md) counted by \(J_0\).
For a new c in step 1 the witness is the outputs of the enclosing
cover so far. All cuts below c have met, c has stayed free, and
some internal cut first met at the last output, either the very
first sweep or the last joint sweep. For the next link in a chain
the preceding complete cover supplies the witness. This also
holds for whole-row covers chained until the root returns.
No packed return can lie strictly inside a whole-row cover because
all cuts meet on it. The width-one case takes one sweep.

By the [ordered graph bound](rank-gap-leaves.md),
\(J_0\le(n-1)^2 M\) for \(n\ge2\). With at most n heights per
row the key count is polynomial in n times \(1+M\). Memoize
both individual covers and chains to the first hit. A chain
walks only new keys until a cached remainder or the hit. It
cannot cycle before the hit. Recursive calls on unfinished
covers strictly decrease the width.

## Querying a suffix

Start with the contact mask of its **input**, already included in
the enclosing mask. Split only at cuts never seen in this suffix
so far. Each piece at the beginning of a phase is Catalan after
translation by its first position. All its internal cuts have met
since the suffix input, with both its exteriors free throughout,
so the [two maxima argument](mass-kernel-rank.md#two-simultaneous-maxima)
applies. Singletons are allowed.

Let e initially be one more than the remaining limit. Scan
pieces from left to right. Query each for \(e-1\) ticks, clipping
at the next head's current site minus one, or at g for the last
piece, with heights translated. On a hit replace e by its time.

Every query is real through the time it returns. The cut on
the left of the first piece stays free through the supplied
limit. Inductively the preceding queries ensure that the left
cut of the next piece stays free through the current \(e-1\).
While this holds, events strictly to its right cannot affect its
evolution up through its own first hit. In particular a proper
piece may be probed beyond an unknown hit of g farther right.
This is why the scan order and the subtraction of one matter.

Read all pieces just before time e, reusing a result or querying
again at this shorter horizon. If that exhausts the limit,
return. Otherwise sweep jointly once. The hit that set e is
valid since its left exterior was certified free through e.
If g is still unreached, at least one internal boundary joins.
All other contacts on the skipped ticks were internal to pieces,
so the mask update uses just the joint output. Thus at most
quadratically many calls in the suffix width suffice. Every
horizon is at most \(\tau-1\), on the free tail at c from step 1.

## Reading inside a cover

Store one branch per split, with the current row, elapsed time
and left chain pointer. For chains store pointers skipping
\(2^k\) covers, assembled backwards at first construction.
There are \(O(n)\) levels since the packed period is below
\(4^n\). To read a chain, greedily skip covers down to the
one containing the requested tick. For a strict interior tick
of a cover take the last branch starting at or before it.
Any joint sweep ending a branch is already a stored row of
the next branch or the end of the cover. Thus an interior
read needs only one recursive left read and one suffix
calculation to the requested offset. The latter is already
certified to have no outer hit. Recursion decreases width.

This proves polynomial overhead per new key, including any
read needed in step 2. Store the starts of the whole-row
covers for binary search. For even period p, inspect the
last position at \(p/2\) for equality with \(n-1\) to obtain
\(\epsilon\), taking zero for odd p. The pulse count is
\((1+\epsilon)p-n+1\), as in the [merge counter](rank-merge.md).
All times have \(O(n)\) bits. Balanced dictionaries suffice
for the bit bound.

## Cost of sharing powers across repeated excursions

The included backend caches a clipped \(2^k\)-step arc by
normalized row, height and k. Compute the second half only if
the first did not hit. An arbitrary horizon is a sum of such
lengths. Thus equal buffers starting in the same phase reuse
the calculation even at different sites or with different
prefixes. Nothing is expanded after a clipping hit.

Write \(a=\log_2\alpha\), with \(\alpha=4\), or
\(\alpha=\sqrt{27/4}\) for even packed widths. For a fixed
strip width r there are at most \(2\alpha^r\) distinct
normalized input rows to the dyadic recursion. Indeed the
rows are Catalan and, at even packed widths, restriction at
free cuts and translation preserve the
[two sectors](rank-gap-capacity.md). There are polynomially
many heights and exponents. Independently every requested
horizon is at most \(2\alpha^{n-r}\) by the distinct left
rows. Unfolding the dyadic recursion literally costs at most
a polynomial times the horizon per query. The total bit cost
therefore satisfies
\[
 \operatorname{poly}(n)\left(1+M+
 \sum_{r=1}^{n-2}\min(\alpha^r,(1+M)\alpha^{n-r})\right)
 \le \operatorname{poly}(n)\sqrt{(1+M)\alpha^n}.
\]
Here \(M\le(n-1)p\) and \(p\le 2\alpha^n\). This estimate
is also available in related form by
[counting right pieces](rank-gap-tapes.md). The point of
the reduction is that any faster clipped power procedure
can be used directly, even one giving no information at
intermediate ticks.

### Applying the unchanged-buffer test to the horizons

Suppose \(\log M=o(n)\). Let \(\mu=a\) unconditionally
under that assumption. Under the additional hypotheses of
the [capacity estimate (6)](rank-strip-capacity.md#rates-for-the-packed-counters),
including \(\log A_{d,1}\le\lambda d+o(d)\), one may take
\(\mu=\min(a,(a+\lambda)/2)\). Then
\[
                         \log_2 T\le\mu(n-r)+o(n)
\]
for every positive horizon in the reduction.

To check the improvement, take an interval of outputs on
which c stays free. In the [ordered occurrence forest](rank-gap-leaves.md)
every leaf of this interval has width at most c. Ascend to
its first ancestor of width greater than c. Such an ancestor
exists because sinks have width n. Its contact cut b is the
width of the preceding child, hence at most c. Its witness
contains the given leaf and a contact at c. If its closing
contact at b is inside the interval then the witness began
before the interval, so this is the first b-contact inside.
If later, it is the first b-contact after the interval.
Thus at most \(2c\) such ancestors are needed. Each has at
most M children since child types in one list are distinct.
Each child has width at most c and either is a singleton leaf
or has span at most \(2^{\mu c+o(n)}\) by applying (6) to
its own children, whose width is at most c. For the case
\(\mu=a\) one can just use the distinct left rows on the
original interval. Summing gives the claimed horizon bound.

If a clipped power routine takes \(2^{\sigma r+o(n)}\)
bit operations on the queries above for some \(\sigma\ge0\),
race it against literal stepping. Maximizing the cheaper
exponent over r gives total cost
\[
               2^{\,n\mu\sigma/(\mu+\sigma)+o(n)} .
\]
For \(\sigma=a\) the dyadic backend already gives this bound,
including the third exponent when \(\lambda=0\). For
\(\sigma=0\) the reduction would be subexponential with
**no** unchanged-buffer hypothesis. It suffices to obtain
that power bound for queries with both r and \(\log T\)
at least \(\delta n\), for each fixed positive \(\delta\),
since smaller inputs are covered by the elementary bounds.
No such power bound or subexponential M bound is proved here.

## Checks

    from rank_strip_queries import StripCounter
    table = StripCounter()
    print(table.packed(31))
    print(table.read(100))

Fresh tables including the midpoint read give the following
counts. Calls include all repeated requests to the backend.

| n | p | covers | chains | calls | dyadic entries |
|---:|---:|---:|---:|---:|---:|
| 25 | 3753 | 227 | 186 | 479 | 1305 |
| 29 | 11279 | 347 | 292 | 1392 | 9584 |
| 30 | 4702 | 237 | 195 | 423 | 1383 |
| 31 | 115318 | 1348 | 1053 | 12747 | 106715 |
| 34 | 8920 | 295 | 251 | 799 | 3765 |

The [tests](test_rank_strip_queries.py) check every queried
arc against an actual packed interval through width 18,
every random access through width 23 and sample counts
through width 34 against the merge counter. They also
compare isolated suffixes with literal sweeps.

    uv run --locked pytest -q test_rank_strip_queries.py

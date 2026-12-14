# Random access from peak choices without numerical clocks

Give only the choices in the [walk construction](gap-walks.md),
with one extra distinction for a repeated valley. Omit the
final walk entirely. Even for a compressed representation one
can recover the physical count, **any inverse phase**, or a
specified peak, in polynomial work in the representation size
and width. No time, position, pile size or duration has to be
stored.

The input here is promised to describe the packed lap. This
is a decoding theorem. The [reference encoder](gap_peaks.py)
takes a whole lap. A construction bound from width alone needs
another argument.

## Words

Write a word for each walk \(i=1,\ldots,n-1\), one letter per
peak starting at time zero. Use T and O unchanged. Write R
instead of S if the immediately preceding peak, cyclically,
is also shared and exactly two layer ticks earlier. This means
that the earlier peak's right valley is the current peak's
left valley. In testing this condition count a preceding R
as shared too.

The words for width four are

    SS
    RRTS
    RRRSR

The walkers start together so the first letter is S or R.
A repeated valley across the chosen seam results in an initial
R. The number of peaks in the first walk here is two.
The last displayed word has five peaks. The omitted last
walk has six peaks, the ordinary period.

Indeed assign the letters weights
\[
             S\mapsto2,\quad R,T\mapsto1,\quad O\mapsto0 .
\]
The sum on a word is the number of valleys on the next walk,
which is also its number of peaks. The last walk stays on
edge n since this gap is always positive. Thus the last sum
is exactly p. At width one use \(p=1\).

## Ascending the words

In coordinates
\[
              a=(s+h-n)/2,\qquad b=(s-h+n)/2
\]
for a time s and position h, an ascent increases only a, and a
descent increases only b. The a-coordinate of a peak is exactly
its [ordinary inverse time](gap-walks.md#which-ordinary-phases-are-peaks).
For peak k, indexed from zero, call this time \(a_i(k)\).
The omitted walk has \(a_n(k)=k\).

To query a peak at a nonfinal walk i, count the total letter
weight W through that peak **inclusive**, and let d count the
trailing consecutive O letters through that position. If the
weight of the first letter is c, then
\[
                     a_i(k)=d+a_{i+1}(W-c).
\]
In fact the last valley contributed by a shared peak is its
right valley, with the same a. At T there is one valley, also
with that a. A valley has the a of the peak immediately before
it. At the first letter its last valley follows peak zero of
the next walk, explaining the subtraction of c. Each trailing
O adds just one to a. Such a peak has an empty physical site
\(i-1\), so the preceding tick could not have had both sites
\(i-1,i\) positive by the inverse rule. That tick also gives
a peak. This proves the formula even at a run of skipped peaks.

If there are m peaks on the walk, the b-coordinate of peak k
is \(b_i(k)=p-a_i(m-k)\), setting \(a_i(m)=p\). This follows by
reflection of the path about time zero. Consequently peak k
has layer time \(a_i(k)+b_i(k)\) and height \(n+a_i(k)-b_i(k)\).

## The row between peaks

For \(0\le t<p\) binary search for the first k with
\(a_i(k)\ge t\), allowing the endpoint \(k=m\). The total
mass strictly before physical site i at time t is
\[
                              n+t-b_i(k).
\]
At a peak this is the height. At any earlier intervening tick
the adjacent physical sites are both positive. The total thus
increases by one per tick until that peak by the
[inverse flux](local-history.md). Differencing these totals gives
the entire row, with exterior totals zero and n. For even p,
an occupied terminal site at \(p/2\) determines the midpoint bit.

A binary concatenation grammar can store length, weight and
trailing O count per rule. The prefix queries then need only
one descent, using complete children for skipped subwords.
With maximum grammar height H, querying one peak uses
\(O(nH)\) arithmetic operations. A whole row takes
\(O(n^2 H \log(p+1))\) operations on integers of \(O(\log(p+1))\)
bits. No product of grammar sizes occurs. With balanced ropes
\(H=O(\log(p+1))\).

Run `python3 -m unittest test_gap_peaks`. The
[index](gap_peaks.py) is tested against every peak through
width 20, physical phases, and random access with \(2^{71}\)
packed width-eleven laps represented by repeated doubling.
Repeated inputs illustrate decoding. A primitive input is
required for the period readout.

# Triple readings can hide a required diagonal

In inverse time write \(S_i=[x_i>0]\), \(P_i=\sum_{v<i}x_v\),
\(R_i=P_i+S_i\) and \(T_i=S_{i-1}S_iS_{i+1}\).
Fix \(j=i+1\). Consider **only** the following choice when
\(T_j(t)=0\). Retain the stay edge of cost zero at j and
decide whether to add the cost-one diagonal from \((i,t)\)
to \((j,t+1)\). The two possible updates are
\[
 R'_j=R_j,\qquad R'_j=\min(R_j,R_i+1).
\]
There is no bounded space-time neighborhood of ordinary triples
that decides this choice on all odd Catalan trajectories, even
with the time parity known.

## An arbitrarily large common neighborhood

The spatially periodic row \((2,3,0)^\infty\) becomes
\((3,0,2)^\infty\) in one [inverse tick](local-history.md#1-enough-local-information).
Thus it shifts left one site each tick and every triple is zero.
Consider two phases at the same pair of sites.

| Piles at \(i,j\) | \(R_j-R_i\) | \(R'_j-R_j\) | Required diagonal |
|---|---|---|---|
| \(2,3\) | 2 | 0 | absent |
| \(3,0\) | 2 | \(-1\) | present |

Indeed the first pair has positive j with a vacant right
neighbor. In the second pair the vacant j receives two, dropping
\(P_j\) by two and raising \(S_j\) by one.

For a prescribed radius \(r\ge1\) let \(m=4r+7\) and take
the finite row
\[
                   (2,3,0)^m\,0^{2m}.
\]
It has odd width \(5m\), total mass \(5m\) and every prefix
has mass at least its length. At \(i=6r+9\) take the two
times \(3r,3r+4\), of equal parity. All triples centered from
\(i-r\) through \(j+r\) at offsets \(-r,\ldots,r\) agree
with the infinite pattern. Indeed the inverse rule has radius
one. Including the two neighbors for the triple tests, the
entire dependence interval on the initial row lies between
\(i-r-1-(4r+4)\) and \(j+r+1+(4r+4)\), inside the repeated
part. The central pairs are exactly the two rows of the table.

## A finite packed example

On the width-25 packed lap use \(i=21,\ j=22\) at inverse
times 1379 and 2317 from the root. **All** the triples across
the entire row agree at every offset from \(-2\) through 2.
In both central rows \(R_i=22,\ R_j=24\). The pairs are
\((3,0)\) and \((2,1)\), respectively, with \(R'_j=23\)
and 24. This rules out temporal radius two even with the two
current masses supplied.

The unbounded-radius construction uses general Catalan rows.
It leaves larger temporal radii on packed laps open, as well
as other ways to propagate the readings.

    python3 -m pytest -q test_rank_triple_gate_obstruction.py

# Reading a gap on the opposite side of a reflection

Use one-based particle ranks, zero-based sites, and the internal
gaps \(z_j=p_{j+1}-p_j\), \(1\le j<n\). At each rank \(i\) of
a Catalan state let \(a\) count the particles still in its pile,
including rank \(i\) itself. Let \(g\) be the distance to the
next occupied site, using zero if there is none. Equivalently
\(a-1\) is the run of zero gaps starting at \(i\), and \(g\)
is the next positive gap if present.

On the ordinary canonical lap \(x(t)=A^t R_n\), this pair at
time \(t\) can be read from just the internal gaps at
\[
 t'=n-i-t \pmod {p_n}.
\]
In the gap word at \(t'\), start at rank \(i\).

* Count the ones up to the first gap of size at least two,
  or through the end if necessary. Add one to get \(a\).
* Take the initial run of ones of length \(h\) up to the
  first gap \(w\ne1\). If such a \(w\) occurs, then
  \[
    g=h+\max(1,w).
  \]
  Otherwise \(g=0\).

The site of rank \(i\) is the same at both times. These are
exact phase and multiplicity statements. The [inverse run
test](peak-gap-runs.md) also finds large gaps locally within
a bounded number of inverse ticks, at a different phase.

## Two words sharing one particle

Put \(C_i=D_n A_n^{i-1}\), using the
[particle reflection](family-reversal.md). This involution
uses at rank \(j\) the position in \(A^{i-j}x\). It fixes
the site \(b=p_i(x)\) of the shared particle. It has a useful
factorization even when \(i\) splits a pile.

Take the first \(i\) particles of \(x\) padded to width \(i\),
giving \(u\). Take particles \(i,\ldots,n\), with site \(b\)
as their origin and width \(n-b\), giving \(v\). In \(C_i x\)
these two words are exactly
\[
 D_i A_i^{i-1}u,\qquad D_{n-b}v .
\]
The right-hand word uses its actual mass \(n-i+1\). Recombine
them with the shared particle counted only once.

Indeed rank \(j\le i\) uses \(i-j\) forward ticks. The
[forward causality bound](controlled-peak-recursion.md)
allows removal of all particles after \(i\) for this sample.
In the reverse direction, rank \(i+j-1\) uses \(j-1\) inverse
ticks. Each inverse update depends only on the preceding rank
and the ranks from the updated one onward, with the same right
boundary in both computations. After \(j-1\) ticks the sample
therefore agrees with rank \(j\) in the suffix. This also proves
the factorization for the extreme ranks.

In particular for \(x=u_0\Vert v\) at a balanced cut of width
\(i-1\), this reads
\[
 C_i x=(D_{i-1} A_{i-1}^{i-1} u_0)\Vert D v .
\]
Indeed the first \(i\) particles are \(u_0\Vert(1)\),
and the [contact reflection](reverse-erasure.md) gives
the stated prefix. There is no assumption of independence
of the two ordinary trajectories for many ticks.

## Proof of the gap rule

The suffix \(v\) starts with \(a\) at site zero. If \(g>0\),
write \(v=(a,0^{g-1},w_0)\), with \(w_0\) a positive-headed
word. By creation,
\[
 D v=J^a(0^g,D w_0),\qquad J y=A(y+e_0).
\]
Each of the first \(g-1\) injections, if performed, creates
one new initial singleton and sweeps the remaining positive
tail once. If \(a<g\), this gives
\[
 D v=(1^a,0^{g-a},A^a D w_0).
\]
The initial positive run has length \(a\), and the first
non-one gap in the suffix is \(g-a+1\) after \(a-1\) ones.

If \(a\ge g\), injection \(g\) instead pulls a positive cell
into the last leading zero. This leaves \(g-1\) singletons,
then a pile of at least two and a zero. Each further injection
preserves the positive prefix and extends the run by one site,
again leaving a zero. There is enough room since \(n-b\ge
n-i+1>a\). Thus the initial positive run has length \(a\),
with first non-one gap zero after \(g-1\) ones. When there
is no next occupied site, \(D v\) simply consists of \(a\)
ones padded by zeros. Counting distinct sites in a positive
run proves the first rule in all three cases. The second follows
from the stated first non-one gaps. On the canonical lap the
operator \(C_i\) is exactly the given time reflection.

For example, at width at least two the head satisfies \(a\ge g\) whenever \(g>0\) by the
prefix inequality. So the largest internal gap **starting at
the head** is one plus the largest initial singleton count
among the phases other than the all-one word. More generally
at any fixed rank \(i\), \(h\ge0\), \(g\ge h+2\), the two
internal gap patterns
\[
 0^h,g \qquad\text{and}\qquad 1^h,g-h
\]
occur equally often. This equality survives conditioning on
any specified site of rank \(i\), or on a set of first-\(i\)
particle words closed under the displayed prefix reflection.

Run `python -m unittest peak_gap_reflect_test` to check the
[factorization and the two scalar rules](peak_gap_reflect.py)
on every Catalan word through width eight and the phase rules
on ordinary canonical laps through width 19.

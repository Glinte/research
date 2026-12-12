# The largest gaps occur on triangular flanks

Fix \(K\in\{2,4,8,16\}\), \(n\ge2K+1\), and
\[
 B\ge n-K-1.
\]
At width 33 and above one can take \(B=n-17\). Every
canonical internal gap **above** \(B\) occurs on a triangle
about a block start. This describes all such gap values,
ranks, times and multiplicities from the heads at the
\(K\)-zero section.

At rank \(i=n-1\), suppressing all gap gates that would
exceed \(B\) subtracts one from the period if that gap ever
exceeds \(B\), zero otherwise. The amount subtracted from
the terminal count equals the [portal bit](peak-gap-portal.md)
for every \(B<n-1\) in range. There is also a first-and-last
witness rule for the capped rank \(i=n-2\).

## Triangles on the ordinary lap

Number sites from zero. Call \(X(v)=(i,0^{j-1},v)\) an anchor
when \(i<n,\ v_0>0,\ j>B\). Thus the first gap is \(j\) at
rank \(i\). Take \(l=j-B\), where \(1\le l\le K\). About
this phase the gap trace is
\[
 z_i(A^t X(v))=j-|t|,\qquad -l\le t\le l .
\]
Indeed the first \(i\) particles follow the root ramps and
the suffix follows \(A^t v\) independently. At offset \(-a\)
the prefix before site \(j\) is
\((U_a,i-a,0^{j-a-1})\) and at \(+a\) it is
\((i-a,1^a,0^{j-a-1})\), where
\(U_a=A_a^{-a}R_a\). The separation is at least \(B\ge2\).

Conversely suppose \(z_i>B\), writing \(s=p_i\) and
\(j=p_{i+1}\). Then \(s\le K-1,\ j\ge K+1\), and the
first \(K\) cells have mass \(i\ge K+1\) with site \(K\)
empty. Use the [unimodal kernel](unimodal-return-kernels.md)
and its [prefix description](section-prefix-recognizer.md),
as in [depth surgery](depth-surgery.md). This works on every
cycle meeting the \(K\)-zero section, including the canonical
one. The balanced autonomous prefix is impossible. The
contact and expansion prefixes are precisely the two ramps
with \(s\) the distance to the section, \(0\le s\le K-1\).
In the remaining drain case the first \(K\) cells are
\((i-K+1,1^{K-1})\), again the positive ramp at \(s=K-1\).
Across these ramps the tail from site \(j\) is separated
and its first positive site stays fixed. Hence the row
belongs to the stated triangle. At positive \(s\) the two
ramp directions differ since the last occupied prefix cell
has pile \(i-s\ge2\) on the negative flank and one on the
positive flank. This proves uniqueness.

For each rank, let \(c_g\) be the number of occurrences of
gap \(g\) and \(a_g\) the number of corresponding anchors
with \(j=g\). For all \(g>B\) one has
\[
 c_g=a_g+2\sum_{j>g}a_j.
\]
For \(i=n-1\) or \(n-2\), there is at most one anchor even
across both ranks together, by [the unique opposite head
block](peak-gap-center.md). Every such tail has at most two
units, so \(A D v=v\). These triangles can consequently
be read directly from that opposite block.

## Replacing a triangle under a gap cap

Take one rank \(i\). Use \(A^{[i,B]}\) from
[single-gap surgery](peak-gap-cap.md). For each anchor let
\[
 W(v)=A^{-l}X(v),\qquad E(v)=A^l X(v).
\]
Here \(j\) is recoverable from the length of \(v\).
The ordinary passage \(W(v)\to E(v)\) takes \(2l\) sweeps.
The capped passage takes \(2l-1\) sweeps and ends at
\(E(A^{-1}v)\). Both passages advance the suffix once per
sweep. The site \(j\) stays occupied throughout.

For \(l=1\) this follows by suppressing the pull of the last
prefix particle from site one. For \(l\ge2\), the first
capped step parks that particle at site \(l\) and sends the
first \(i-1\) particles to \(A_{i-1}^{1-l}R_{i-1}\).
They then progress from this negative flank to
\(A_{i-1}^{l-1}R_{i-1}\). During the intervening steps
their last position is at most \(l-2\), so the parked unit
is untouched. On the final step the gap cap again suppresses
the pull from \(l\). This gives prefix
\((i-l,1^l,0^{j-l-1})\) as required. There is no intervening
witness \(W\) since site \(l\) contains one unit throughout
the interior and every \(W\) has at least two there.

## Reconstructing the ordinary lap with one or two units left

Take \(i=n-1\) or \(i=n-2\) with \(B<i\). Include every
admissible anchor at this rank, whether canonical or not.
Its head exceeds \(K\) and its next \(K\) sites are empty,
so each involved cycle satisfies the triangle description.
Mark the root as well and let \(P\) advance to the next
mark under the ordinary sweep. Then **\(P\) is an involution**.
Indeed reflection reverses the order of the block starts on
each involved cycle and fixes every mark individually,
since all their tails are fixed by \(A D\). This forces
the next mark to equal the previous mark.

Set \(F(v)=A^{-1}v\) on marked tails and fix the root.
This too is an involution since every orbit of a word of
mass at most two has length at most two. Under the capped
sweep, mark \(W(v)\) instead of \(X(v)\) and keep the root.
The induced permutation on the labels becomes
\[
 Q=P F .
\]
In fact the replaced triangle starting at \(W(v)\) reaches
\(E(Fv)\), then follows the ordinary cycle to the next
witness or root. Every ordinary crossing on that cycle
lies on a marked triangle, so nothing else is changed.
Neither of the two short passages can contain the root.
The root itself advances along an ordinary stretch.

Since \(F Q F=Q^{-1}\) and \(F\) fixes the root, the capped
root lap contains both members or neither of each two-cycle
of \(F\). With at least one witness, write its first label
as \(v\). This is also the only nonroot label on the
ordinary root lap, since \(P\) is an involution. Its
last capped label is \(Fv\). Let first and last hit times
be \(a\le b\), starting at zero at the root. Write \(V(s)\)
for capped visits through phase \(s\) inclusive, \(q,w\)
for capped period and visits, and \(x_b\) for the last
witness state. The ordinary answers are
\[
 p=q+a-b+1,\qquad
 v_{\rm count}=w+V(a)-V(b)+(x_b)_{\rm last}.
\]
Indeed replace the capped interval from \(a\) up to but
excluding the exit after \(b\) by the single ordinary
passage from \(W(v)\). The last capped passage has the
same tail evolution as that ordinary passage starting
one sweep later, since \(A^{-1}v=A v\). This proves both
counts. With no hit the laps coincide.

At \(i=n-1\) the tail is stationary. Thus \(a=b\) whenever
a hit occurs. A lost terminal visit means \(j=n-1\),
exactly the portal. At \(i=n-2\) a two-unit pile and
two adjacent singletons exchange, while two separated
singletons are stationary. For example width 14 at rank
12 capped at nine gives two witnesses, at times 159
ticks apart. The period is \(356-159+1=198\).

Run `python -m unittest peak_gap_triangle_test` to check the
[implementation](peak_gap_triangle.py). The tests compare
the histograms and both rank reconstructions through width 27,
a width-32 case, and the explicit passages on all balanced
tails through mass six in width 33. These high caps leave
the number of capped steps uncontrolled as \(n\) grows.

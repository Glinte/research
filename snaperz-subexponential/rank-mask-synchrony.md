# A common elapsed time at both boundaries

Use the [noncollision clocks and local records](rank-mask-powers.md)
on the inverse packed lap. Let \(M_i=[x_{i-1}>0][x_i>0]\),
\(N_i(t)=M_i(-t)\) and \(P_i=\sum_{j<i}x_j\).
Write E for cyclic factor score. Suppose
\[
 \mathbb E_{i\ne j}\log E(M_i,M_j)=o(n),\qquad
 \max_h E(M_h,M_{h+1})\ge 2^{\epsilon n}
\]
along a subsequence, for fixed \(\epsilon>0\). The expectation
is over distinct internal edges.

The two zero clocks at cuts \(l<h<r\) can run at different
rates. Their displacements across a family of windows nevertheless
have the same order, and satisfy a joint restriction on the two
periods. Here h denotes the edge of a witnessing pair.

**Result.** For every fixed record radius b, one can take the
aligned windows of the power test with both boundary bands common
in both orientations. Write R for their number, exponential in n
at a rate independent of b. For each boundary \(i=l,r\), let
\(p_i\) be the least period of its common ordinary record \(W_i\)
on the zero interval specified below. There are integers
\[
       0=D_0<D_1<\cdots<D_{R-1}=D,\qquad
       0=d_i^0<d_i^1<\cdots<d_i^{R-1}=d_i .
\]
All \(d_i^a\) are multiples of \(p_i\). For any two windows
\(a>f\), **the same** elapsed time \(D_a-D_f\) spans exactly
\(d_i^a-d_i^f\) zero gaps at each edge, in both orientations,
at the positions in (3) below. Other stretches of the same
number of gaps in the interior have durations within \(n-i\)
of this time. In particular
\[
      \left|D_a-D\,\frac{d_i^a}{d_i}\right|\le n-i.             \tag{1}
\]

Put \(U_i=d_i/p_i\). At least one of the following holds.

* **Exact proportionality.** With \(g=\gcd(U_l,U_r)\ge R-1\)
  there are distinct integers \(0\le k_a\le g\) with
  \(d_l^a/d_l=d_r^a/d_r=k_a/g\). Thus every \(D_a\) is
  within \(n-r\) ticks of \(k_aD/g\).
* **A product bound.**
  \[
                p_l p_r\le
          \frac{4(2n-l-r)d_l d_r}{D(R-2)}
          \le\frac{8nD}{R-2}.                                  \tag{2}
  \]

In the second case at least one period is at most
\(\sqrt{8nD/(R-2)}\). Separate spacing gives only
\(p_i\le D/(R-1)\) on each edge. The proportional case is
unresolved, and D can itself be exponentially large.

The shifts can also be required to
[break every corresponding period](#the-same-shifts-break-periods-on-both-boundaries)
of both run lengths and transfer amounts on one common slot.

## Choosing both boundaries

Use the [marked windows](rank-mask-passages.md#a-common-strip-in-many-windows)
with \(\epsilon\) decreased as there, and take
\[
  Q=2^{\lfloor\epsilon n/128\rfloor},\quad
  G=Q^{\epsilon/16},\quad m=\lfloor\eta n/3\rfloor
\]
with fixed \(\eta>0\) small enough for
\(\binom{n+3m}{3m}\le Q\). We have \(h\ge2m\) by the
prefix argument there. The windows are anchored at t and
disjoint even with margins \(5L\) about \([t,t+QL)\), with
\(L\ge Q(k+n+1)\). Each has first occurrences of nonwrapping
k-words of the target pair in at least G slots of length L.
There are at least \(2^{\epsilon n/2}/4\) windows.

In fact \(n-h>2m\) for large n. Otherwise choose three disjoint
left bands \([l-b-3,l+b+1]\) centered in
\([h-m,h-\lceil m/2\rceil]\) with every cross pair good,
meaning of score at most a common \(2^{o(n)}\). Such bands
exist since b is fixed and only \(o(n^2)\) pairs are bad.
The [ordinary alignment](rank-mask-passages.md#aligning-the-observations)
on these three parts costs \(O(Q)2^{o(n)}\) classes and fixes
at least one whole band about an origin \(u\in[t-L/64,t]\).
The [backward support fill](rank-mask-fibers.md#which-paths-survive)
fixes \(S_l\) in the interior at constant cost. Fix the final
row of \([l,n)\) at \(u+(Q+2)L\), costing at most Q choices.
[Backward replay](rank-mask-bidirectional.md#replaying-a-strip-from-the-right)
now gives the target masks throughout \([0,(Q+2)L)\) relative
to u. It applies also at \(r=n\), since the outgoing flux there
is identically zero and the same isolated sweep undoes the
strip update. Two windows remain, contradicting first occurrence
of a mark in the later one.

Thus take three left bands as above and three right bands of
the same form centered in \([h+\lceil m/2\rceil,h+m]\).
One may restrict the choices on each side to **any** fixed
positive fraction of that side. Random choices have probability
\(o(1)\) of an overlap or a bad cross pair. Apply the
[two alignments](rank-mask-powers.md#aligning-both-orientations-on-a-common-band)
to this six-part graph. Each neighborhood omits at most one
whole part from its coverage. Thus the two neighborhoods have
at least one common whole band on each side. In a largest
joint class call their centers l and r. The ordinary masks
about \(u_a\) and reflected masks about \(v_a\) agree within
each orientation on \([-4L,(Q+4)L)\), with both origins
in \([t_a-L/64,t_a]\). Fix the terminal bits for the support
fill in actual inverse order in all four bands. Also fix the
ordinary row of \([l,r)\) at \(u_a-2L\), at cost at most Q.

## Zero times and elapsed times

Write \(\delta_a=u_a-v_a\) and
\(B=\lfloor L/(128(n+1))\rfloor\). Bin the \(\delta_a\)
in intervals of diameter B, costing \(O(n)\) choices. At
edge i use the integer zero indices starting at zero at the
packed root in both orientations. Let \(x_i^a,y_i^a\) be
the indices of the first ordinary and reflected zeros at or
after \(u_a,v_a\) respectively, and put \(z_i^a=x_i^a-y_i^a\).
Write \(T_i(q),R_i(j)\) for their common zero times relative
to these origins, using indices relative to \(x_i^a,y_i^a\).
Thus \(T_i(0),R_i(0)\) are the first nonnegative zero times.

The [matching zero rule](rank-mask-diagonals.md#the-path-in-the-other-time-direction)
in both directions gives
\[
\begin{aligned}
 R_i(q+z_i^a)&=T_i(q)+\delta_a+n-P_i(u_a+T_i(q)),\\
 T_i(j-z_i^a)&=R_i(j)-\delta_a-n+P_i(-v_a-R_i(j)).
\end{aligned}
\]
Indeed a reflected zero of global index y is the negation
of the ordinary zero of index \(-y\). Applying the matching
rule there gives the second line. Both formulas apply to
source zero times in \([-2L,(Q+2)L)\), since the destination
is within \(L/64+n\) ticks of the source in relative time.

Fix the four masses on these right sides at \(q=j=0\),
losing at most \((n+1)^4\) choices. Altogether the two
alignments and all refinements cost \(Q^3 2^{o(n)}\) classes,
leaving at least \(Q^{50}\) windows. For either edge we have
\[
   \delta_a-\delta_f
     =R_i(z_i^a)-R_i(z_i^f)
     =T_i(-z_i^f)-T_i(-z_i^a).                                \tag{3}
\]
The \(z_l^a\) are distinct. Equal displacements would give
identical left currents on \([-2L,(Q+2)L)\) by the matching
rule. With the fixed initial row and right mask, ordinary
strip replay contradicts the later mark. By (3) and strict
increase of the zero times, sorting by \(\delta_a\) sorts
both displacement lists strictly. Put
\[
         D_a=\delta_a-\delta_0,\qquad d_i^a=z_i^a-z_i^0 .
\]
For \(a>f\) the zero gaps lie in \([1,n+1]\), so
\[
      d_i^a-d_i^f\le D_a-D_f\le(n+1)(d_i^a-d_i^f).
\]
In particular \(D\le B\). Subtracting the matching formulas
at any common q or j in the stated time range gives the
duration estimate for stretches beginning at \(q+z_i^f\)
in R or \(j-z_i^a\) in T, since \(i\le P_i\le n\).

Take the ordinary zero indices with
\(-2L\le T_i(q)<(Q+2)L\) for the common \(W_i\) word.
As in the [period argument](rank-mask-powers.md#one-period-for-all-displacements),
the reflected record with lists exchanged is common on the
matched range. Each displacement difference is therefore a
period. These differences are at most B and the word has
length at least \(QL/(n+1)-1\), so its least period \(p_i\)
divides them all.

## Summing the duration errors

Fix i, abbreviate \(d=d_i,\ h'=d_i^a\), and write
\(f(q)=R_i(q+z_i^0)\) and \(A_a(q)=P_i(u_a+T_i(q))\).
For \(0\le q<d\) we have
\[
           f(q+h')-f(q)=D_a+A_0(q)-A_a(q).
\]
Indeed \(T_i(q)\le n+(n+1)B\) lies well inside the range.
Let \(*=R-1\) denote the last window. Telescoping gives
\[
 \sum_{q=0}^{d-1}(f(q+h')-f(q))
       =\sum_{q=0}^{h'-1}(f(q+d)-f(q)).
\]
After substitution the error on each overlapping term is
\(A_*(q)-A_a(q)\), and on the remaining terms it is
\(A_0(q)-A_a(q)\). Thus \(|dD_a-h'D|\le d(n-i)\),
proving (1).

The R points \((d_l^a/d_l,d_r^a/d_r)\) lie in the unit
square on a rectangular grid of spacings \(1/U_l,1/U_r\).
By (1) their two coordinates differ by at most
\((2n-l-r)/D\), so their convex hull has area at most
\(2(2n-l-r)/D\). If the points are collinear, they lie
on the diagonal through the two corners. The common fractions
are multiples of \(1/\gcd(U_l,U_r)\), proving the first case.
Otherwise triangulate the hull using every point as a vertex,
subdividing edges at collinear points. There are at least
\(R-2\) triangles, each of area at least \(1/(2U_lU_r)\)
by the integer determinant bound. This proves (2).

## The same shifts break periods on both boundaries

We can take a subfamily still of size \(R\ge Q^{44}\), sorting
and indexing again from zero so (1) and the alternatives hold
for this subfamily. At both edges i, write \(X_i\) for preceding
1-run lengths at ordinary zeros, and \(F_i^a\) for amounts sent
at those zeros in window a. There is a common ordinary time
interval inside the aligned windows such that, on its zero
indices at each i, **none** of the words \(X_i,F_i^a\) has any
of the periods
\[
                  d_i^c-d_i^f,\qquad c>f .
\]
In particular all periods \(e p_i,\ 1\le e<R\) fail there too.
Indeed among R multiples of \(p_i\) two must agree modulo
\(e p_i\), and a period implies all its positive multiples.

Choose a slot marked in at least \(Q^{49}\) windows, beginning
at offset \(A=jL\) from the respective anchors. Use the same
relative offsets
\[
       [A-L/2,A+5L/2]
\]
about u for ordinary replay and v for reflected replay, rounding
inwards. In the latter replay use the negatives of these ticks
in increasing inverse time. In each replay fix the row on
\([l,r)\) at the initial tick and just after the final tick.
Also fix \(P_l\) at the initial reflected tick and \(P_r\)
just after the final reflected tick. This costs at most
\(Q^4(n+1)^2\) choices, leaving the claimed size.

For **each** replay and either i, any two members must have
different signed current words at i. If the left currents
agreed, the initial strip row and common right mask would
give the same strip evolution. If the right currents agreed,
the final strip row and common left supports and masks would
do so by backward replay. In the reflected replay the fixed
mass on the corresponding end also gives \(P_h,P_{h+1}\) on
the whole replay interval. The [rank identity](rank-mask-powers.md#using-the-other-replay)
therefore gives both masses on \([A,A+2L]\) about v, with a
tick to spare. Positive increments give the target masks.
Thus agreement in either replay would repeat the later marked
k-word, since both choices of origin are at most \(L/64\)
before the anchor and \(k\le L/Q\).

Use the ordinary interval \([A-L,A+3L)\) about u. It lies
inside \([-2L,(Q+2)L)\) even at the last slot. Every mismatch
is at a zero, as collision currents are always minus one.
At a reflected mismatch with relative zero index j the amounts
in windows c and f are
\(X_i(j-z_i^c),X_i(j-z_i^f)\) by the matching rule. Both
positions lie in the stated ordinary interval since the change
of relative time is at most \(L/64+n\).

At an ordinary mismatch of c and f with relative zero index q,
their two amounts appear in **any** retained window a at
\[
                 q+z_i^c-z_i^a,\qquad q+z_i^f-z_i^a.
\]
Indeed these are the positions reading the same reflected
run lengths as the two mismatching amounts. The shifts cost
at most \((n+1)B\) ordinary ticks, so both positions are
inside the interval. This proves the simultaneous failures.

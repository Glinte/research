# A product test from local repetitions of a shared word

Suppose we want to check \(A B=D+C\) on three separately
compressed words
\[
                  (S,A),\quad (S,(B,D)),\quad C.
\]
We can exploit agreement on S without pairing A and B.
In the Snaperz application S is the schedule of visible
episodes. A and B give an initial wait length and an
adjusted discharge flag. They can come from independent
predictions at different sites.

## A sufficient scale

At integer scale \(L\ge1\) join positions i and j if both
inclusive neighborhoods in S of radius \(L|i-j|\) fit and
are equal. Take the connected components of this graph.

**Product theorem.** Suppose **on each component either A
is constant or B is constant**. The choice may depend on
the component. Then the [product check](rank_product_alignment.py)
decides the equation in deterministic polynomial bit work
in L, the grammar sizes, the bit lengths of the numerical
letters and the logarithm of the word length plus two.
It never needs the components as input. On arbitrary inputs
the work has the same bound and an inconclusive result
is possible. A positive result always certifies the equation.

The scale condition passes to subintervals and larger scales.
This extends the [separation criterion](rank-alignment.md)
for disjoint marks. For instance, for disjoint binary A and
B it is equivalent to no component seeing both kinds of one.
Here the two summands can vary even when the product is
constant. A scan that just compares A with B would not
check the equation.

## The linear part of the proof

First check the lengths and the equality of S by compressed
comparison. Use the [linear scan](carry-return-linear.md#a-scan-with-margins)
on three columns with two changes. For each dyadic interval
\([u,u+k)\) let
\[
                  M=(4L+4)k,\qquad w=\lceil k/3\rceil .
\]
Attempt a certificate only if \([u-M,u+2M)\) fits. Use this
larger interval to select the lowest grammar rule at whose
seam the interval crosses. Round its start down to a bin
of width w inside the rule. Use the three rule and bin
names and the parity of \(u/k\) to group attempts at this
scale. A rule has \(O(L)\) relevant bins. Within each
template measure coordinates relative to the bin start
plus M. The three offsets of the current start in these
coordinates are \(x,y,z\) in \([0,w)\).

As in the linear scan keep independent rows
\((X^x,X^y,X^z)\) over the rational function field in X,
where X acts by forward translation. Insert an independent
row and recurse on the two halves. Outside the margins also
recurse. At a single position test the equation literally.

For a dependent row take the nonsingular minor with
determinant P used by the linear scan. Write \(P_j\) for
the determinant replacing basis row j by the current row.
Then
\[
       P(X)(X^x,X^y,X^z)-
       \sum_j P_j(X)(X^{x_j},X^{y_j},X^{z_j})=0.            \tag{1}
\]
Every exponent of P and the other determinants lies in
\([0,k)\), since \(3(w-1)<k\). Put \(h=\deg P\).

Apply this signed combination to the errors \(AB-D-C\),
translating by \(-h\) as in the linear scan. For each
\(0\le t<k\) it combines terms from the current interval
at \(u+t+e-h\) and from the basis intervals at
\(u_j+t+e-h\), with e a determinant exponent. The linear
terms D and C cancel by the second and third columns of
(1). The product terms need a further test.

## The nonlinear part

Form a weighted bipartite graph. Each monomial with
coefficient c and exponent e in the signed determinant
for an offset triple \((x',y',z')\) contributes weight c
to the edge
\[
                   (\alpha,\beta)=(x'+e-h,\ y'+e-h).
\]
Combine equal edges and remove zero weights. By the first
two columns of (1), **the weights sum to zero at every
vertex**. At the current t, the uncanceled expression is
\[
                       \sum c_{\alpha\beta}
                            A(t+\alpha)B(t+\beta)          \tag{2}
\]
in the two template coordinate systems. Each graph has
at most 24 edges by the determinant expansion.

In each connected part take any one edge \((p,q)\).
The contribution of that part to (2) is unchanged if
every product there is replaced by
\[
          (A(t+\alpha)-A(t+p))(B(t+\beta)-B(t+q)).
\]
Indeed the other terms are multiples of vertex sums.
Use the [four-word check](rank-alignment-four.md) to
certify that for all t in the interval, at least one of
these two differences vanishes. Use slices of length k
with S included, and the same scale L. If any check is
inconclusive stop with no answer. Otherwise (2) vanishes.

Now all the earlier errors used in (1) are known to be
zero. In fact parity gives \(u_j\le u-2k\) and the
determinant exponents are below k. Among terms from the
current row, the leading coefficient of P multiplies the
error at \(u+t\) and the other terms use earlier positions.
Induction on t certifies the interval. This proves soundness
without assuming anything about S except the initial equality.

## Why the four-word checks succeed

Realize **all** the translated template slices in the current
occurrence. For a left vertex \(\alpha\) start at
\(u+\alpha-x\), and for a right vertex \(\beta\) at
\(u+\beta-y\). All these starts are within \(2k\) of u.
For each graph edge, the S letters on these two slices
agree, including margins of \(4Lk\) on both sides.
Indeed the monomial came from one actual alignment, the
current one or a basis one. In that occurrence both
endpoints are at the same actual position \(u'+t+e-h\).
The corresponding letters and margins fit in its two
rule occurrences, since \(|e-h|<k\) and the original
interval used M. Using the same rule and bin in the
current occurrence preserves these template letters.

Agreement propagates throughout each connected part.
At a fixed relative position the copies in the whole
input are at most \(4k\) apart, so they lie in one
scale-L component. The k-letter slices have a common
S word. Any edge in its own scale-L graph is an edge
between the corresponding positions of any one slice
in the whole word. Thus a connected component of the
slice graph, taken over all four slices, lies in a single
whole-word component. There A is constant or B is constant.
This is exactly the sufficient condition for the four-word
check. No construction of a product grammar is involved.

There are polynomially many groups, with at most three
independent descents per group and \(O(L)\) additional
boundary descents per level. Dependent rows use constantly
many polynomial four-word checks, even on false proposals.
The number of visited intervals is bounded by twice the
number of descents plus one. This proves the claimed work.

## Counting the packed period

Let E be the [individual first-hit score](rank-flux-tokens.md#results)
with \(u,Q,W\) on each edge. At each site take the two
[visible schedules](rank-flux-multi.md#score-and-theorem)
at radius zero. On every visible episode S consists of
the visible entry \((m,z,u,T)\) and, when \(Q=1\), the
long entry \((m,Z,u)\). Use the same first-episode
conventions. Optionally add the index in the visible list
modulo a power of two f, starting at zero. Put
\[
                  A=a,\qquad B=I\lor\neg(uT).
\]
Write L for the least scale satisfying the product theorem
at every site, and take \(f=1\) to omit the index.

**Counting theorem.** From n alone AlignedVisible finds
the first packed return, midpoint bit and pulse count in
deterministic \(\operatorname{poly}(n,E,L,f)\) bit work.
In particular no additional multiple-discharge flags enter
E. Whether these parameters are subexponential is open.

The [new verifier](rank_product_alignment.py) keeps the
earlier checks and uses the product scan as a fallback.
On the list of completed visible episodes test
\[
            a B=d+q_s I,\qquad
            d=\sum_{i<s}(1+\gamma_i),
\]
with notation as in the [amount check](rank-visible.md#amounts).
For I one this is the exact required equation. For I zero
the right side vanishes by construction. A genuine sole
discharge with \(a>0\) has \(u=T=1\), so the change of
multiplier cannot reject a true history. Success always
implies the original test.

On a true proposal, the prediction theorem bounds the four
tapes and the full visible gap check. The
[schedule argument](rank-flux-multi.md#why-the-true-pairings-are-small)
gives small grammars for \((S,a)\) and \((S,(I,d))\)
separately. The transfer tape gives \(q_sI\) separately.
The phase f costs at most f copies of each rule. These
schedules and letters on completed episodes are prefixes
of their true words. Thus the product test succeeds on
every true proposal when the budget reaches a polynomial
in the stated parameters. The verifier tries powers of
two for f and L up to the current budget. The original
[discovery loop](rank-visible.md#cost-and-checks) therefore
gives the claimed cost without knowing any parameters.

## Checks

The [tests](test_rank_product_alignment.py) check signed
inputs, a dependent row with a failing product comparison,
a compressed example of length \(2^{22}\) and a changed
final letter. They force the new fallback on every prefix
and during discovery at widths 2, 5, 8 and 11. The
[scale census](rank-product-alignment-census.md) measures
the components on literal packed laps.

    uv run --frozen pytest -q test_rank_product_alignment.py

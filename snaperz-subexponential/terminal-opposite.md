# Increasing deadlines and positive coefficients for terminal activation

Use the inverse sweep I, with sites numbered from zero. For \(u\ge0\)
let \(W(n,u)\) count Catalan rows of width n on which site i is
positive somewhere in \(0,\ldots,u+i\), for each i. Include the
empty row. These deadlines have the opposite slope from the
[terminal atom counts](terminal-atom-growth.md).

Let \(\tau(w)\) be the first **positive** time when
\(I^t(w\Vert1)\) ends in one. Define

\[
   P(r,u)=\#\{w\text{ counted by } W(r,u):\ \tau(w)>r+u\}.
\]

In particular \(P(0,0)=1\) and \(P(0,u)=0\) for \(u>0\).
These numbers give a positive recurrence, and a test for a strict
improvement on base four. With \(\beta\) the exact growth constant
of all directed N atoms,

\[
\begin{aligned}
  \beta &= \lim_{n\to\infty} W(n,0)^{1/n}
          = \sup_{n\ge1} W(n,0)^{1/n},\\
  \beta<4 &\iff
  \limsup_{r\to\infty} \left(\max_{u\ge0}P(r,u)\right)^{1/r}<4 .
\end{aligned}                                                    \tag{1}
\]

It suffices to rule out sequences \(r\to\infty\),
\(\log(1+u)=o(r)\) with \(P(r,u)=4^{r-o(r)}\). That step
remains open. The atom growth constant concerns all possible
words, with no restriction to the packed component.

The same P entries give [a nonnegative transfer matrix](#one-matrix-for-rows-and-rings)
of size \(h+1\) for the common activation horizon h. It counts
both closed Catalan words and labelled rings of equal mass and
width. Its edge labels correspond to actual contiguous blocks
of sites under the [physical factorization](#physical-blocks).

## The first sweep

For \(n\ge1\) we have

\[
 W(n,u)=[u>0]W(n,u-1)+
              \sum_{r=0}^{n-1} P(r,u)\,W(n-r-1,u+r).           \tag{2}
\]

When every site has a positive observation after time zero
within its deadline, take one inverse sweep and decrease u.
This requires \(u>0\) and is reversible by one ordinary sweep.
Otherwise take the rightmost site r whose only positive
observation through \(d=u+r\) is at zero. Write \(x'=Ix\).

In \(x'\), the suffix y strictly after r evolves independently
long enough to meet its deadlines. Indeed site r is zero at
times 1 through d, so a change at r can first affect site
\(r+j\) at time \(d+1+j\) by the
[radius-one rule](bulk-stationary-law.md). The argument
also covers \(d=0\). Thus y is covered with allowance d.
It is balanced since coverage under a closed left boundary
forces every prefix mass to be at least its length, and the
whole suffix has mass at most its length. For the prefix
claim a first strict deficit gives a zero just after a
balanced word, which stays zero permanently.

Consequently the first \(r+1\) cells of \(x'\) are balanced.
For \(d>0\), their last cell is zero. Its right neighbour
in x was zero too, since an occupied site next to a positive
right neighbour stays positive under I. Hence if w is the
prefix of x of length r, the length-\((r+1)\) prefix of
\(x'\) equals \(I(w\Vert1)\). This follows by the gate on
the initial positive pile and the zero, which leaves one
for the inverse sweep on its left. For a terminal r its
initial occupancy is already one. At \(d=0\), r is zero
and balance gives the same formula.

Thus w is balanced and satisfies the earlier deadlines.
Indeed first activation at a site depends only on the prefix
through that site, since while it is zero its outgoing gate
is inert. The silence of site r through d gives
\(\tau(w)>d\), so w is counted by \(P(r,u)\).

Conversely, from any such w and y take

    x' = I(w || 1) || y,       x = A(x').

The initial r cells are w and site r is positive. Its
prescribed silence through d follows from the same first-hit
test. The suffix has the required later observations by
finite propagation. This inverts the split.

## Encoding and growth

Equivalently encode a word by a list of pairs \((v,w)\).
With current allowance u choose \(0\le v\le u\) and a word
w counted by \(P(r,v)\). This uses \(r+1\) cells and leaves
allowance \(v+r\). Stop on empty. Indeed the choice of v
encodes \(u-v\) applications of the first term of (2).
The list determines the row uniquely for its initial allowance.

In particular lists starting from zero can be concatenated since
their first choice of v is zero. For fixed component widths the
split is recovered by their lengths. Thus \(W(n,0)\) is
supermultiplicative. Its growth rate is at most \(\beta\) by the
[linear deadline bound](terminal-atom-growth.md#growth-under-a-linear-deadline),
using the common horizon \(n-1\). Conversely, prepend the packed
root of width \(h+1\) to any row covered by the fixed horizon h.
It activates its ith site at time i, and its terminal zero
isolates the suffix up to and including output h. The result
meets the increasing deadlines at allowance zero. Taking the
supremum in h proves the first line of (1). The upper bound
also holds for every fixed initial allowance u.

## Physical blocks

Let \(a_i\) be the first inverse time site i is positive. For
now take a row with every site eventually active, equivalently
an [erodible](peak-gap-moments.md#a-sorted-factorization-of-every-erodible-row)
row. Cut after each strict right-to-left record of \(a_i-i\).
In particular the first cut is after the **rightmost** maximizer.
Within each resulting block z of width \(r+1\) use local indices.
For some \(u\ge0\) the times satisfy

\[
        a_i\le i+u\quad (0\le i\le r),\qquad a_r=r+u.            \tag{3}
\]

**All activation times are unchanged by running the blocks in
isolation.** To see this, consider the first cut r with \(a_r=d\).
At distance j to its right activation occurs strictly before
\(d+j\), so the suffix has the same first activations with
a closed left edge. The prefix retains its first activations
since each first hit uses only the word through that site.
Both parts are covered, hence balanced. Recurse on the suffix.

Conversely these blocks concatenate freely subject to the one
condition \(u_{\rm next}\le r+u\). Indeed the earliest possible
influence on site j of the next block is at time \(r+u+1+j\),
strictly after its prescribed activation. The condition makes
the successive block ends strict records from the right, and
no other site can be a strict record.

The number of possible blocks in (3) is exactly \(P(r,u)\).
With [particle reflection](crossing-duality.md#3-a-particle-diagonal-is-an-involution)
D, the bijection is

\[
                    z=A^u D(w\Vert1).                          \tag{4}
\]

Here is the deadline check. For a Catalan input, meeting every
deadline \(u+i\) is equivalent to each cut i attaining zero
prefix surplus by \(u+i\). Zero surplus before a site forces
it positive. Conversely suppose the surplus at j stays positive
through \(u+j\). Take the first cut k to its right whose
**initial** surplus is zero. At each intermediate cut a first
zero requires a zero one cut earlier on the preceding tick, by
the inverse gates. So cut \(k-1\) stays positive through
\(u+k-1\). Site \(k-1\) starts empty and remains so to that
deadline, since its first activation would give zero surplus
at \(k-1\). This contradicts coverage.

Surplus zero at cut i means precisely that particle i is
at site i, numbering both from zero. The reflection formula
shows that on \(A^u D x\) this particle at inverse time t
has its position on x at inverse time \(u+i-t\). This reverses
the test window for each cut separately. At the final cut
zero surplus and terminal occupancy are equivalent. Thus
the involution \(A^u D\) exchanges (3) with the increasing
deadlines and a terminal site occupied only at time zero
in its window. Such an input is exactly \(w\Vert1\) from
the definition of P, proving (4).

## One matrix for rows and rings

Use the following nonnegative matrix \(M_h\), indexed from
zero through h. Each row u has

* one edge to \(u-1\) if \(u>0\),
* \(P(r,u)\) edges to \(u+r\) whenever \(0\le r\le h-u\).

Label the latter edges by (3). For example

    M_3 = [ 1 1 1 1 ]
          [ 1 0 0 1 ]
          [ 0 1 0 0 ]
          [ 0 0 1 0 ]

Let \(V_h(n)\) count Catalan rows of width n fully activated by
time h and \(D_h\) be their [reciprocal polynomial](terminal-atom-growth.md).
Then

\[
    V_h(n)=(M_h^{n+h})_{h,0},\qquad
    D_h(t)=\det(1-tM_h),\qquad
    \beta=\lim_{h\to\infty}\rho(M_h).                           \tag{5}
\]

Indeed take the physical blocks in order. From state h descend
to the u of the first block, take its labelled edge, descend
to the next u, and continue. Finally descend to zero. The
prescribed heights \(u+r\) are the terminal activation times,
and their maximum is the all-site activation time. There are
\(n+h\) steps since each labelled edge spends one step and
adds r descents. The reverse construction concatenates the
labels. The lower-left entry of \((1-tM_h)^{-1}\) is
\(t^h/\det(1-tM_h)\) by the unit subdiagonal. This proves
the determinant identity. Its nearest reciprocal root gives
the spectral radius. The matrices are nested and the growth
claim now follows from the definition of \(\beta\).

For n positive the number of **labelled rings** of n cells
and mass n fully activated by h is

\[
                         \operatorname{tr}(M_h^n).              \tag{6}
\]

This follows from (5) and the [ring formula](peak-gap-moments.md#reading-launches-on-a-ring),
and admits a direct bijection. Extend the activation times
periodically to the integers. Strict records of \(a_i-i\)
scanning from the right are well defined and periodic in
location. Cut as before. Each block retains its activation
times with closed edges by the same propagation argument.
Each has at least as much mass as length, forcing equality
in every block. Conversely a cyclic list of blocks with the
same allowance rule works. At a first discrepancy in a
prescribed activation, the preceding block end has been
silent on earlier inputs strictly before its scheduled
activation, too late to cause that discrepancy.

To keep labels even on a periodic ring, put the edge for
a block starting at site q at walk time \(q-u\) modulo n.
The spacing to the next edge is \(1+r+u-u_{\rm next}\),
giving exactly the intervening descents. Conversely an edge
at time s from u places its block at site \(s+u\). The
spacings then give consecutive disjoint blocks of the
prescribed widths. No quotient by rotation is taken.

## A strict growth test

For every fixed r and u one may repeat arbitrary choices of the
same size \(r+1\) and allowance u, starting from u. Therefore
\(P(r,u)\le\beta^{r+1}\). For the converse use the
[erasure count](rank-release-renewal.md#reversing-the-eroder)
\(E_r\) of all width-r erodible rows with no time limit.
Every row counted by W is erodible by
[finite activation](peak-gap-moments.md#a-sorted-factorization-of-every-erodible-row).
Each such row w is eligible for at most \(\tau(w)\) choices
of allowance. Summing the numbers of legal next gaps gives

\[
 \sum_{u\ge0}P(r,u)\le E_{r+1},\qquad
 (r+u+1)P(r,u)\le E_{r+1}.
\]

In particular only subexponential allowances can witness
growth four. The total critical weight is strictly below one,

\[
       \sum_{r,v\ge0}P(r,v)4^{-r-1}\le
          \sum_{j\ge1}E_j4^{-j}=:q<1 ,
\]

since the containing Catalan series has nonempty sum one and
misses occur already at width four.

Now suppose \(P(r,v)\le \eta^r\) for all sufficiently large r
and all v with some \(\eta<4\). Choose \(a>0\) small enough
that \(qe^{2a}<1\). For a large fixed cutoff L set
\(\epsilon=a/L\) and \(z=e^\epsilon/4\). From allowance u give
each step choosing v and w of width r the weight

\[
             z^{r+1}e^{\epsilon(v+r-u)}.
\]

Summing on \(r<L\) and \(v\le u\) costs at most \(qe^{2a}\).
The remaining sum is bounded uniformly in u by

\[
         \frac{z}{1-e^{-\epsilon}}\sum_{r\ge L}
                   (\eta e^{2\epsilon}/4)^r = o(1)
\]

as L grows. Hence the total step weight is uniformly less
than one. All finite lists from zero have finite total
weight by geometric summation. The exponent in the extra
factor telescopes to the nonnegative final allowance times
\(\epsilon\). Thus \(\sum_n W(n,0) z^n\) converges, giving
\(\beta\le1/z<4\).

## Recovering the pieces from the activation polynomials

Use the [denominators](terminal-atom-growth.md#computing-the-diagonal-counts)
\(D_h(t)\) of the common-horizon counts. Set \(D_{-1}=1\).
Then

\[
\begin{aligned}
   W(0,u)&=1,\\
   [t^n] W_u(t)D_{u+n-1}(t)&=0\qquad(n>0),\\
   P(r,u)&=[t^{r+1}]W_u(t)(D_{u+r-1}(t)-D_{u+r}(t)),\quad
       W_u(t)=\sum_{n\ge0}W(n,u)t^n .
\end{aligned}
\]

This last coefficient is nonnegative even though the differences
of the D polynomials can have negative coefficients.

To prove the identities take upper triangular matrices indexed
from zero with entries at \((i,j)\) as follows.

    U = W(j−i,i),     B = [t^(j−i)]D_(j−1)(t),     C = Catalan(j−i).

Then \(C=CBU\) by the rightmost missed site. If this site
ends a prefix of length k it is zero through \(i+k-1\).
Hence the suffix is covered independently with allowance
\(i+k\), by the same propagation argument as in (2). The
silent prefix count is the coefficient of degree k in the
Catalan series times \(D_{i+k-1}\), and k zero allows full
coverage. Conversely every such pair works. Thus \(U=B^{-1}\),
giving the W formula.

To obtain the P formula shift both indices of U and B down
one, putting a one followed by zeros in row zero and zeros
below it in column zero. The new matrices \(U',B'\) are
inverse. Off its diagonal \(B'\) has entries
\([t^{j-i}]D_{j-2}\), including row zero since the polynomial
has degree at most \(j-1\). Now (2) reads \(U=(1+P)U'\),
with P strictly upper triangular and entries \(P(j-i-1,i)\).
Taking \(P=U(B'-B)\) proves the formula.

The [implementation](terminal_opposite.py) returns both rows
of counts at any fixed u. The first ten \(W(n,0)\) are

    1, 1, 2, 4, 8, 18, 40, 92, 214, 504.

The [tests](test_terminal_opposite.py) compare against direct
deadlines through width nine, verify the bijection through
width eight and concatenate pairs of width-five records.
They compare (5) and the labelled paths on words through
width seven and verify (6) in both directions on rings
through width five, for every h from zero to six.

    python3 -m unittest test_terminal_opposite

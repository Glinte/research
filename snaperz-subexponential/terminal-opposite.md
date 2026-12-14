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

    python3 -m unittest test_terminal_opposite

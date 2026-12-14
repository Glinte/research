# A nonlinear target for a sum of arbitrary grammar words

Suppose we need to verify
\[
             P(t)=f(X_1(t),\ldots,X_s(t))=\sum_{i=1}^r T_i(t)
\]
at all positions of separately compressed words of length N.
Take fixed positive s and r and an integer-valued f computable
in polynomial bit cost on letters. In particular we can take
\(s=r=2\) and \(f(x,y)=xy\).

**Only the X words need repetition bounds.** If each one is
a substring of a [nested repetition](rank-power-words.md)
of depth d and width W, the [comparison](rank_power_sum.py)
takes deterministic bit work
\[
        2^{O((d+1)^2)}(W\log(2+N))^{O(d+1)}
                            \operatorname{poly}(g).
\]
Here g includes all the original grammar sizes and letter
encodings. There is no charge for a joint grammar of any
two words or for a grammar of P. On arbitrary inputs the
time bound holds with an inconclusive answer allowed.
Every definite answer is correct.

## Which questions to ask about P

Use the [sum scan](rank-product-sum.md#a-sum-with-a-prescribed-arithmetic-target)
on the T grammars. The same proof works with just two
operations on the target.

* Read one letter at u.
* Given a length k and at most \((r+1)!\) weighted starts
  \((c_j,u_j)\), decide whether
  \[
                 \sum_j c_j P(u_j+t)=0,\qquad 0\le t<k.
  \]

Indeed in a dependent block starting at u, let D be the
nonzero basis minor and h its degree. A monomial of weight c
and degree e in D supplies \((c,u+e-h)\). A monomial in a
row replacement supplies the negative weight and uses the
earlier row's start instead of u. There are at most r basis
rows, each determinant has at most \(r!\) terms and each
degree is less than k. Margins make every slice legal. The
identity holds for the sum of the T words by the polynomial
row dependence. Its current leading term reads position
\(u+t\) with nonzero coefficient. All other terms read earlier
positions. Thus on a verified prefix the identity on P is
necessary and sufficient by induction on t. This is the
interface used by [equal_target](rank_product_sum.py).

## Checking a signed sum of translated copies

Parse each X just once using the
[power parser](rank-power-words.md#discovering-the-repetitions).
In the resulting list each letter occurrence has a unique
description in one of the sets
\[
                  a+\sum_\ell p_\ell x_\ell,\qquad
                  0\le x_\ell\le b_\ell .
\]
For each start \(u_j\) copy the s lists replacing a by
\(a-u_j\). Add **one more reading**, constant with location
set exactly \([0,k)\). No clipping of individual axes or
parsing of shifted subwords is required. In particular the
shifted starts can be negative.

Ask the [tuple checker](rank-power-words.md#checking-all-combinations)
to reject simultaneous letters giving a nonzero signed sum
of the f values. Every tick in the block has exactly one tuple
of readings. The extra reading excludes any common occurrence
outside the block. The number of lists is bounded by
\(1+s(r+1)!\), so one intersection uses \(O(d+1)\) variables
with the constant depending only on the arities. The signed
weights have bounded bit size for fixed r. The number of
blocks examined by the scan is polynomial in the original
grammar sizes and the bit length of N, independently of d.
This gives the claimed cost.

As a shortcut first compare the target with its initial letter
using only s lists. On success a single
[linear comparison](carry-return-linear.md) with a constant
suffices. This matters for two disjoint pulse trains whose
product vanishes while both summands vary.

The [tests](test_rank_power_sum.py) include changing products,
a damaged interior letter, mixed signs, cancellation by two
Thue–Morse words, and shifts for which the answer changes
when the block length grows from one to two. The
[visible counter](rank-power-windows.md) uses this result
on two different product equations.

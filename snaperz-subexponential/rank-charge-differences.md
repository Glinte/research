# Counting from differences between signed charges

Number sites from zero and use the inverse packed lap of width n
starting at the root. Write \(P_i\) for the mass before i and
\(m_i=P_i+y_i\) for its [adjusted mass](rank-clock-charges.md).
At each transition a birth of size h at i gives charge \(u_i=b-h\),
where b is the number of left collisions in the run. All other
transitions have \(u_i=0\). Thus \(u_i=m_i'-m_i\).
Let g count distinct nonwrapping k-factors divided by k, maximized
over positive k with minimum one.

**Theorem.** Choose an **unordered** pair of distinct receiving
sites \(1\le i<j<n\) uniformly. It suffices for deterministic
subexponential counting from n alone that
\[
                    \mathbb E[\log g(u_j-u_i)]=o(n).             \tag{1}
\]
Equivalently one can score the adjusted interval total
\[
             m_j-m_i=\sum_{s=i}^{j-1}x_s+y_j-y_i.
\]
Differencing costs a factor of at most two in g, and integration
needs only one starting value in \([-n,n]\).

More generally use any group and fixed injective maps \(f_i\)
from the charge alphabets into that group. Replace the measured
word by
\[
                     W_{ij}=f_i(u_i)f_j(u_j)^{-1}.
\]
The maps may vary by width and site. For example take bitwise
XOR of the integers \(n+u_i,n+u_j\), or differences modulo
\(2n+1\). These are conditions on the true lap. The counter
does not use the maps or even require their description.

For a concrete bound take \(16\le m\le n/10\). Among pairs with
\[
               \min_{1\le a\le4} |j-i-am|\le 7,
\]
suppose fewer than \(m/256\) have score above Q, where \(Q\ge1\).
Then the maximum individual occupancy score is at most
\[
              (n+1)^{14}\binom{n+6m+8}{6m+8}
                                      \operatorname{poly}(Q).   \tag{2}
\]
Thus one such scale with \(m=o(n),\ \log Q=o(n)\) suffices.
Growth on the packed laps remains open.

The [oriented sum test](rank-charge-pairs.md) measures both
orders to distinguish changes in the individual charges. Here
even a complete list of group differences can lose a common
change at every tick. The strip dynamics supply the missing
value at no additional cost in starting states.

## One of two inputs is always known

Take a strip \([l,r)\) as in the
[eight-input calculation](rank-charge-bands.md#a-strip-costs-eight-charge-words),
with \(l=0\) or \(l\ge7\), and at most one exterior.
Make the following list of sites.

* If \(l>0\), take \(l-6,\ldots,l\) and also \(l+1\).
  Include r when \(r<n\). Use strips with \(l+1<n\).
* If \(l=0\), take \(r-1,r\) with \(2\le r<n\).

Choose a reference site z outside the list. At each site i on the
list give only \(X_i=f_i(u_i)f_z(u_z)^{-1}\). Give the same
initial data as for the original strip, namely the seven left
masses and counts if used, and the strip row including the
adjusted terminal at r if internal.

These data determine every pile of the strip throughout the
observation. Indeed suppose the original charges through all
preceding ticks are known. They give the current strip row.
The seven-site theorem determines the left masses through the
current tick using just those earlier transitions, and the
[strip update](rank-prefix-input.md#exact-evolution-on-a-strip)
then gives the row. At an exterior use zero flux.

For \(l>0\) let \(s=l\), otherwise let \(s=r-1\).
Both s and \(s+1\) are on the list. At the current tick
\[
 \begin{array}{ll}
 x_s>0 &\Longrightarrow u_s=0,\\
 x_s=0 &\Longrightarrow u_{s+1}=0 .
 \end{array}                                                     \tag{3}
\]
An occupied pile cannot be born, and an empty pile cannot send
a positive amount. For the indicated zero at i, compute
\(f_z(u_z)=X_i^{-1}f_i(0)\). Multiplication on the right now
gives every \(f_i(u_i)\) on the list. Invert the maps on their
images. This completes the induction. In particular the
reference charge itself need never be predicted.

For a fixed factor of the simultaneous X readings the only
cost is the number of initial lists. This argument works
even when the comparison starts in the middle of a run.
The signs and multiplication order are immaterial when using
integer differences, since changing the sign preserves g.

## Using only distant pairs

Use the [two alternative lists lemma](rank-charge-pairs.md#two-alternative-lists).
It bounds the score of a target given either of two lists of
bounded length, with at most C possible target factors per
fixed input factor. The bound is C times a fixed polynomial
in the largest joint score of one reading from each list.

For any i and j on different lists, three separate words
suffice to bound this joint score. They are \(X_i,X_j\)
and \(W_{ij}=X_iX_j^{-1}\). Any two letters determine the
third, so the [first disagreement bound](rank-block-breaks.md#counting-first-disagreements)
gives a joint score polynomial in their largest individual
score. This holds for noncommutative groups as well. If a
pair is read in the opposite order, inversion preserves its
score. Passing to cyclic scores costs at most one.

Here are the list positions. For a target site h choose a common
shift \(1\le x<m\). For \(a=0,1,2\) take
\[
\begin{aligned}
 l_a&=\begin{cases}
 h-(a+1)m+x & h\ge3m+7,\\
 0 & \text{otherwise},
 \end{cases}\\
 r_a&=\begin{cases}
 h+1+am+x & h+3m<n,\\
 n & \text{otherwise}.
 \end{cases}
\end{aligned}
\]
These strips contain h, have width at most \(6m+7\) and
satisfy the endpoint conditions above. Use the first two
lists for reconstruction and any site on the third as z.
Pairs on different lists have the prescribed gaps. On the
left the offsets from \(l_a\) range from \(-6\) to 1,
and on the right those from \(r_a\) range from \(-1\)
to zero. A cross-strip gap from a left group to a right
group is \((a+b+1)m+1\) before these offsets, with
\(a\ne b\). Each site moves by x. For an exceptional pair,
fixing two lists and a position on each excludes at most one
x since the order of the positions is fixed. There are at most
\(3\cdot9^2=243\) choices. As \(243m/256<m-1\) for
\(m\ge20\), and there can be no exceptions when \(m<256\)
under the hypothesis, some shift works simultaneously.

The first two lists have ambiguity at most the initial-list
count in (2), and all three scores needed for every comparison
are bounded by \(Q+1\) in cyclic time. This proves (2).
For (1), fix arbitrarily small \(\delta,\eta>0\), try m
between \(\delta n\) and \(2\delta n\) with \(2\delta<1/10\),
and take \(Q=2^{\eta n}\). Only \(o(n^2)\) pairs are
exceptional, and each counts at only constantly many m.
Some m therefore meets the hypothesis. As in the
[oriented calculation](rank-charge-pairs.md#choosing-the-lists),
the upper limit of the largest log-score divided by n is
\(O(\delta\log(2/\delta)+\eta)\). Sending both constants to
zero gives subexponential work by the [site counter](local-history.md).

## Checks

The [replay tests](test_rank_charge_differences.py) hide the same
site's reading from the whole list, using site-dependent encodings
into the noncommutative group of affine maps
\(z\mapsto\pm z+a\bmod(2n+1)\). They reconstruct each physical
row on 72 strips from widths 16, 21 and 22, including both
exterior cases. For the left boundary they keep the possible
count lists using the [local state transition](rank_charge_decode.py).
The tests also check the spatial choices at every target for
\(m=16,23,257\) with \(n=10m\).

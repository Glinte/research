# Two missing masks at even width

For the even packed lap in inverse time let \(S_l=[x_l>0]\)
and \(M_l=S_{l-1}S_l\), with exterior masks zero.
Consider an occupied run of l from g through d. Write a for
its initial wait before the first hit \(M_l=1\), z for the
number of vacant ticks just before g and \(H=x_l(g)\).

For \(1\le l\le n-3\) define a bit \(A_l\) at the **first
occupied tick** of a positive-wait run. Set it precisely if
the immediately preceding run had
\[
                         a=0,\quad z\ge3,\quad H>1 .
\]
It vanishes elsewhere. Use zero outside these cuts.

**Interpolation.** Given the ordinary masks
\(M_{l-2},M_{l-1},M_l,M_{l+3}\), the two missing masks
\(M_{l+1},M_{l+2}\) are determined up to a constant number
of choices per factor with constant margins if \(A_l\) is
also given. Without this bit one need only branch at starts
following a run with zero wait and at least three preceding
vacancies. This isolates an obstruction to extending
[one-mask interpolation](rank-mask-interpolation.md) to a
larger missing interval.

## A bit passed between runs

Obtain \(S_l\) by the [backward scan](rank-mask-bidirectional.md#replaying-a-strip-from-the-right).
Omit negative indices and use \(S_1=M_1\).
Write \(s=S_{l+1}\) and call \(l+t\) even a right tick.
We use the [even sector rules](rank-single-even.md#what-c-alone-gives).
A run starts and ends on right ticks, and a positive wait is
odd. Thus z is odd.

On occupied left ticks s is one. On an occupied right tick t
other than the first, the preceding pair at l was positive.
Hence \(s(t)=S_{l+2}(t-1)=M_{l+3}(t-1)\) since \(l+2\)
was a left member. At a first tick with zero wait, s equals
\(S_l(g+1)\) by the hit. It remains to supply s at the
beginnings of runs with positive wait.

Site \(l+1\) is vacant at the preceding drop d. Its support
on the following tick persists through the next occupied
start of l. It equals the transfer bit \([x_l(d)>1]\).
With a, g, z and H now referring to the run ending at d,
this bit is
\[
 \begin{cases}
 M_{l+3}(g+a-2)&a\ge3,\\
 s(g)&a=1,\\
 M_l(g-3)&a=0,\ z=1,\\
 [H>1]&a=0,\ z\ge3 .
 \end{cases}                                                     \tag{1}
\]
Indeed the pile at the first hit remains unchanged through
the drop. For positive a its value is
\(1+x_l(g+a-1)s(g+a-1)\), giving the first two cases.
For zero wait its value is H.

When \(a=0,z=1\), l dropped at \(g-2\). Its left neighbor
was occupied then and remains occupied through g. The
neighbor at \(l-2\), if present at \(g-2\), would persist
to \(g-1\) and force \(l-1\) to disappear at g. Thus it
was absent at \(g-2\), giving
\(H=x_{l-1}(g-1)-1=x_{l-1}(g-2)\).
Site \(l-1\) was a positive left member at \(g-2\) and
so was already present at \(g-3\). Its own left neighbor
was absent at \(g-3\) by persistence. Consequently
\(H=1+x_{l-1}(g-3)S_l(g-3)\), proving the third case.
These arguments also apply to the head as sender with an
absent exterior left neighbor.

Thus only the last case needs the extra bit when the next
run has positive wait. For finite windows supply the starting
parity and s at the first two occupied starts if necessary,
so that all later uses of (1) have the preceding run and a
test for \(z=1\). Allow three earlier mask ticks and one later
tick. This gives \(M_{l+1}=S_l s\) up to constant ambiguity.
The [one-mask rule](rank-mask-interpolation.md) at \(l+1\)
then gives \(M_{l+2}\) with another constant margin.
At \(l=0\) the head is always positive and the left and
noninitial right tick rules alone give \(M_1\).

## A score consequence

Use cyclic factor score E and let F maximize one and
\(E(M_i,M_j)\) over internal pairs at distances 3 through 8.
If the marks are supplied instead, use \(E((M_i,A_i),(M_j,A_j))\)
and set \(B=0\). For the unmarked version take B to be a bound
on the following count over sites l and lengths. Fix any one
factor of the four supplied ordinary masks at l. Count the
offsets at which \(A_l\) varies among all occurrences of this
factor. Then
\[
          \max_h E(M_h,M_{h+1})\le 2^{2B}\operatorname{poly}(F).
\]
Indeed each interpolation costs at most \(2^B\) extra choices.

Use the [neighborhood lemma](rank-mask-bidirectional.md#a-bound-using-neighborhoods-in-a-graph)
on the internal masks in \([h-7,h+4]\), joining at distances
3 through 8. Only centers \(h-2\le i\le h+3\) can be missing
a target. Fill \(i-2,i-1\) if needed using \(l=i-3\), then
\(i+1,i+2\) if needed using \(l=i\). Both triples ending at
the left cuts and the right readings are available in this
order, as are the marks at the left cuts in the marked version.
For only one internal hole at a row boundary use the original
one-mask rule. Bounded widths cost an absolute constant.

Hence \(\log F+B=o(n)\) suffices for the
[two-mask counter](rank-local-pairs.md). Neither growth
estimate is established here. In particular this does not
settle the average ordinary comparison criterion.

    python3 -m pytest -q test_rank_mask_two_holes.py test_rank_mask_interpolation.py

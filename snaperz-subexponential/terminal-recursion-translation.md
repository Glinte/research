# Whole-period translations for arbitrary suffixes

The [five-tick jump](terminal-recursion-heads.md#a-five-tick-jump)
is one case of an arithmetic rule for the one-particle tree. A long
stay interval in a lower leaf contains translated copies of **every
ordinary suffix cycle**, with the correct terminal weights. The
translation stride is exactly the primitive period of that suffix
cycle. Only one digit of the recursive leaf name changes.

## A finite margin

Keep the [growth notation](terminal-recursion-growth.md). Let
\(T(z)\) be the length of the original stopped code of leaf
\(z\), measured in bits before unary contraction. From the
construction of the new leaves,
\[
  T(i,k)=
  \begin{cases}
    T(i)+1 & k=0,\\
    T(i)+d_i & k=1,\\
    T(i)+2-k & 2\le k\le g_i+1 .
  \end{cases}
\]
Let \(A_m\) be the maximum of \(T\) over leaves of mass \(m\).
Thus \(A_2=1\) and \(A_{m+1}=\max_i(T(i)+d_i)\), with \(i\)
at mass \(m\). The first values from \(m=2\) are
\[
  1,3,7,9,17,23,37,79,108,333,666,759,1516.
\]
These are computed in the same scan as the two matchings.

Fix a lower leaf \(p\) at mass \(r\), height \(h=h_p\).
During its \(g_p\) initial stays, write the old row at time
\(t\) as \(u(t)\) on sites before \(h\), followed by one at
\(h\) and zeros. For a suffix leaf \(z\) of mass \(m\ge2\),
use its recursive name, a tuple of \(m-2\) child numbers.
Concatenate names as tuples. If
\[
                         A_m\le s\le g_p,
\]
the name \((p,s+1,z)\) at mass \(r+m-1\) is the leaf
\[
                 u(s-T(z))\ \Vert\ z
\]
padded with zeros, where the second \(z\) denotes its ordinary
row of width \(m\). Its height and initial stay count are
\(h+h_z\) and \(g_z\). The raw stopped code is that of \(p\)
with \(s\) trailing zero bits removed, followed by the raw code
of \(z\). Conversely, at this digit and margin every valid
continuation of length \(m-2\) is such a suffix name.

**Proof.** Throughout an old stay the isolated sweep of \(u(t)\)
ends in zero. Otherwise the singleton at \(h\) would move. Thus
one may put any ordinary suffix at \(h\) and the two systems
evolve independently throughout the interval, also in reverse
along a supplied trajectory.

At \(m=2\) the new child number \(s+1\ge2\) gives precisely
the singleton append at old time \(s-1\), hence the stated leaf
with suffix \((1,1)\). For induction, take a smaller suffix
leaf \(y\) and a child of it. The lifted \(y\) has the same
stay count because \(g_y+1\le T(y)\) and these forward steps
are independent. It has the same backward excursion duration
because \(T(y)+d_y\le A_m\), so the entire excursion lies
in the independent interval. Its child numbers therefore range
over exactly the suffix child numbers. On raw codes, child zero
appends a zero bit, child one appends a one and \(d_y-1\)
zeros, and child \(k\ge2\) deletes \(k-1\le g_y\) terminal
zeros and appends a one. This proves the claimed concatenation
and its converse.

For its physical interpretation take the indicated row and
run the stopped marker for \(T(z)\) steps. In that time the
suffix stops at its root and the old prefix reaches \(u(s)\).
Thus the remaining code is the one at \(p\) with those \(s\)
zeros removed. Code uniqueness proves the row formula. Again
\(g_z+1\le T(z)\) proves the stay count at the final level.
At the right endpoint \(s=g_p\) the next descent may extend
through the old prefix, so no equality of entire forward runs
at that endpoint is required.

## Translation of the head permutation

Let the suffix mass be \(m\ge3\), and take a suffix head
\((i,b)\) as a leaf \(z\) at that mass. Its ordinary suffix
cycle has primitive period \(P\), visits \(V\) and maximum
occupied site \(M\). If both \(s\) and \(s+qP\) are in the
interval above, \(q\ge0\), the upper head trajectory carries
\[
 ((p,s+1,i),b)\quad\longrightarrow\quad
 ((p,s+qP+1,i),b)
\]
in \(qP\) ticks with \([h=r-1]qV\) terminal visits. The
backward version subtracts \(qP\). Here \(i\) is itself a
tuple, and the final \(b\) is the head bit.

Indeed at every intermediate suffix leaf \(w\) observed
after \(a\) ticks the new anchor is
\[
                     s+a+T(w)-T(z).
\]
This is nondecreasing by the [nonnegative stopped
clock](peak-gap-stopped.md#3-two-nonnegative-clocks-and-their-exact-refinement)
and has the claimed endpoint. Hence all intermediate leaves
use the same lift formula. Upper leaves correspond exactly to
suffix leaves during the independent interval, and their head
bits agree. The site offset \(h\) proves the visit formula and
bounds every intermediate peak by \(h+M\).

In a forward top-level count keep the ending anchor strictly
below \(g_p\). Then no intermediate label is the packed starting
head, since that head has the last possible digit at each earlier
extension. For a peak search of target \(H\), require \(h+M<H\)
instead. This permits the endpoint \(s=g_p\), since the peak
of a head depends only on heights and stays. In a backward search,
first charge the original list and then charge the translated
interval ending at its start. The cost of the original list
can differ from that of the other endpoint.

## Implementation and work

The [counter](terminal_recursion_translation.py) caches suffix
head cycles through a chosen limit. For instance

    from terminal_recursion_translation import Suffixes, Translated
    oracle = Translated(Suffixes(9))
    print(oracle.count(24))  # (942, 58)

At width 24 two top-level translations with suffix mass eight
alone count 390 and 360 sweeps. Their respective visit counts
are 26 and 24. The smaller match queries still contribute to
the computational cost.

For limit \(L\) the suffix table takes polynomial in \(L\)
times \(S_{L-2}\) work, including all preprocessing. For full
memoization let \(Q\) count distinct sparse query keys. The
[disjoint-search bound](terminal-recursion-sparse.md#resources)
still applies, since each peak-search iteration makes an ordinary
advance or retreat. Top-level translations can now be consecutive.
Each increases a digit and leaves all others unchanged. Every
digit's upper bound is preserved during such a sequence, since
a translation earlier in the name preserves the suffix stays
of all intermediate prefixes. The five-tick jump changes only
the last digit. The first jump at any digit leaves at most
\(O(S_L)\) further unit increases there, by maximality of the
division and the bound on suffix periods. The work bound is
therefore polynomial in \(n\) times \((1+Q) S_L\). With
\(L=o(n)\), the unresolved cost is still the number of smaller
query keys.

Run `python3 -m unittest test_terminal_recursion_translation`
for coordinate and raw-code checks at both ends of a 435-stay
interval through suffix mass eight, direct forward and backward
translations through mass nine and packed checks through width
thirty.

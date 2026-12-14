# Two straight valleys separated by arbitrary motion

Let \(Y=P_i,\ Z_j=P_{i+j}\), and use infinity for an absent
follower. Take two disjoint [straight valleys](rank-periodic-valleys.md#the-stronger-statement).
One goes from g to h, ending at time a, with bottom duration b
and frozen height r. The other goes from k to f, starting at
time \(d>a\), with bottom duration c and frozen height s.
Suppose
\[
                    Y(t)\le m\quad (a\le t\le d).
\]
There are no restrictions on the intervening motions.

**Matching rule.** The possibilities satisfy
\[
\begin{array}{ll}
 b<c &: r\le m+b,\\
 c<b &: s\le m+c,\\
 b=c &: r=s>m+b\ \text{or}\ \max(r,s)\le m+b.
\end{array}
\]

Consequently if \(\min(b,c)\le\min(g,f)-m\), then \(b=c\)
and \(r=s\). Every split from a through \(d-1\) is determined
by the given path of Y. At the outer ends, heights \(g=f\)
give the same split bit, and if \(g\ne f\) the lower end
must split. This extends the straight-valley identity to paths
which can spend arbitrarily long below the outer heights.

There is a slight improvement for equal outer heights \(g=f\).
If \(b=c\le g-m+1\), the two outer bits still agree. Indeed
a split at either requires a frozen height at least \(g+2>m+b\).
If \(b<c\) and \(b=g-m+1\), the bit on the g side is forced
zero. Exchange ends for \(c<b\).

## The first follower above a sloping bound

Between ordinary times a and \(d-1\) the least j with
\(Z_j>m+j\), and the value there, are invariant. Every earlier
follower remains below or at its bound, since a right move
ends just one above its updated predecessor. The first follower
above its bound has gap at least two on update and stays fixed.

At time a the incoming valley gives
\[
    Z_j(a+1-j)\le m+1\quad(j<b),\qquad
    Z_b(a+1-b)=r-[r=h+1].
\]
The first \(b-1\) satisfy \(Z_j(a)\le m+j\) by unit speed.
During the updates of the b-th to time a its updated predecessor
is at most \(m+b-1\), by the same estimate starting at time
\(a+2-b\). Thus the first excess occurs at b with value r
if \(r>m+b\), and strictly later otherwise. For \(b=1\)
there is no update to check. The outgoing formula at time
\(d-1\) reads
\[
    Z_j(d-1)\le m+1\quad(j<c),\qquad
    Z_c(d-1)=s-[s=k+1].
\]
Comparing first excesses proves the rule. In the first stated
consequence the shorter duration forces an excess because
\(r>g,\ s>f\). The [reset](rank-follower-reset.md) with
\(b\le g-m\) supplies the entire low strip.

## Factors inside a protected interval

More generally whenever \(r>m+b\), the first \(b-1\)
followers at a form the staircase \(h+1,\ldots,h+b-1\).
Apply the reset proof with \(r\ge h+b+1\) in place of
\(g+1\ge h+b+1\). They evolve deterministically from Y with
an untied exterior. This covers the case where the frozen
height is known from additional information.

Suppose Y stays in \([\ell,m]\) in the interval. Given a
factor of Y wholly inside, the number of possible **joint**
factors of Y and the first \(b-1\) followers, including their
split bits and Y's split bits, is at most
\[
                   \binom{m-\ell+2b-2}{b-1}.
\]
Indeed the initial follower positions form a nondecreasing
list in \([\ell,m+b-1]\) and subsequent updates need only
the new Y and this list. Thus even a window missing both
valleys has a subexponential multiplier for \(b=o(n)\),
by the binomial bound \(\binom{N}{j}\le(eN/j)^j\) for
\(j>0\). The case \(b=1\) costs one. This gives no bound
on the number of windows near the ends of protected intervals,
or on the number of unprotected intervals.

The [tests](rank_follower_bridge_tests.py) check the matching
rule on packed laps, including nonadjacent pairs.

    python3 -m unittest rank_follower_bridge_tests

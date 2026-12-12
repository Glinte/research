# Individual translations with an address-dependent margin

The [whole-period translation](terminal-recursion-translation.md)
uses the largest stopped clock of an entire suffix mass. A single
leaf query only needs the clocks of a few specific addresses and
their ancestors. This permits arithmetic translations even when
the stay interval is too short to fit a full suffix period.

Write \(T(x)\) for the original stopped clock of a leaf and set
\[
  B(x)=\max_{y\text{ a prefix of }x} T(y)
\]
using prefixes of its recursive name in the [one-particle
tree](terminal-recursion-growth.md). Include the leaf itself.
Fix a lower leaf \(p\) with \(g_p\) stays. For a suffix leaf
\(x\), abbreviate \([s,x]=(p,s+1,x)\) and call \((s,x)\)
admissible here if \(B(x)\le s\le g_p\).

**Local lifting.** For each admissible pair the physical state at
\([s,x]\) is the old prefix at time \(s-T(x)\) followed by
\(x\), with zero padding as usual. The initial stay count and
the height increment are exactly those of \(x\). To see this,
repeat the proof for the uniform margin. At a child numbered one
the backward excursion of its parent must fit. Its required
margin \(T(y)+d_y\) is the clock of the child itself. At zero
and at a number at least two the child rule either appends a
zero bit or uses only the available parent stays. Thus the
ancestral maximum suffices at every step.

If ordinary suffix states \(x,y\) are both leaves and \(y\) is
reached after \(a\ge0\) ticks, put
\[
                     t=s+a+T(y)-T(x).
\]
Whenever both endpoint pairs are admissible, those same ticks
carry \([s,x]\) to \([t,y]\). Indeed the whole physical interval
lies in the independent portion of the old stays. Its terminal
site motions are identical up to the fixed offset \(h_p\). By
the [stopped-clock inequality](peak-gap-stopped.md#3-two-nonnegative-clocks-and-their-exact-refinement)
one has \(t\ge s\).

## Forward margins

The left margin is automatic at every later leaf. More precisely,
write \(L(x)=B(x)-T(x)\) for the time that must already have
elapsed in the old stay at the start of a lifted leaf. On **any**
path of length \(a\) from a leaf \(x\) to a leaf \(y\) using
ordinary or stopped steps in any order,
\[
                         L(y)\le L(x)+a.
\]
In particular \(s\ge B(x)\) implies \(t\ge B(y)\) above.

To prove the inequality extend \(L\) to a function \(V\) on the
entire stopped basin. At mass one put \(V=0\). At each higher
mass use the [one-particle decomposition](peak-gap-tree.md).
Write \(Jx\) for the tied extension and \(a(x)\) for a singleton
append. Set \(V(Jx)=V(x)\), set \(V=L\) on leaves, and on
every unary chain from a leaf put \(V=L\) of that leaf plus the
number of stays so far. We prove simultaneously
\[
             V(Ax),\,V(Px)\ \le\ V(x)+1
\]
for ordinary and stopped sweep. This holds directly at masses
one and two.

Assume the inequalities at the lower mass. Write
\(\lambda(x)=L(a(x))\) for each lower row. If its next move
is a stay after \(t\) previous stays from \(y_i\), the append
is child \(t+2\) and \(\lambda(x)=L(y_i)+t=V(x)\). If its
next move is a right step to \(y_i\), put \(d=1\). If its
next move is a left step, let \(y_i\) be the leaf reached by
the matching right step and \(d=d_i\). Then the append is
child zero or one respectively, so
\[
       \lambda(x)=\max(0,L(y_i)-d)
                 =\max(0,V(A^d x)-d)\le V(x).
\]
These formulas follow by updating the maximum over prefix clocks
when appending a digit. In particular \(\lambda\le V\), with
equality at every stay.

* From \(Jx\) the upper step reaches \(J(Px)\) or \(a(Px)\).
  Both values are at most \(V(Px)\).
* From \(a(x)\) over a lower right step the upper step reaches
  \(a(Ax)\) or \(J(Ax)\), both with value at most
  \(V(Ax)=L(y_i)\le\lambda(x)+1\). Over a lower stay it
  reaches \(J(Ax)\), with value at most \(V(x)+1=\lambda(x)+1\).
* From \(a(x)\) over a lower left step the upper path is a chain
  of \(d-1\) stays and a left step to \(J(A^d x)\). The
  intermediate values grow by one each time and the endpoint
  has value \(L(y_i)\le\lambda(x)+d\).

This proves the induction. In particular, even paths with
arbitrarily many suppressed right moves have the same forward
margin property.

## Ordinary and head successors

For the ordinary leaf successor use \(a=1+g_x+s_x\).
The inverse uses the same formula solved for \(s\). The
trajectory encounters no extra leaves, since a suffix of mass
at least two at its own site zero would have a pile of at least
two there.

For a head \(x=(i,b)\) use the ordinary duration to the next
head in the smaller system. This too gives the first such
successor in the full system. The number of leaves to the
next head is determined by \(g_i\) and \(b\). The initial
margin includes the prefix \(i\), so the lifted \(g_i\) is
exact. These formulas work without requiring that the margins
of all intermediate suffix leaves fit.

## Match labels

Suppose \(U_x\) closes at \(D_y\) in the suffix. The match in
the larger system is
\[
 m([s,x])=[t,y],\qquad
 t=s+g_x+s_x+d_y+T(y)-T(x),
\]
provided \((s,x)\) is admissible and \(t\le g_p\).

Indeed take \(g_x+s_x+1\) **stopped** steps from \(x\).
These trim its trailing right edges and suppress the next right
move, reaching the internal node immediately after \(U_x\) by
the [lexical rule](terminal-recursion-growth.md#matchings).
Then take \(d_y-1\) ordinary steps to \(y\). This mixed path
gives precisely the stated anchor. It has nonnegative anchor
increment by the stopped-clock inequality and the equation for
a stopped step. When \(x\) is the last leaf, suppressing the
right move uses the root loop, so \(t\ge s+1\).

The forward margin result makes the endpoint admissible.
The same mixed path can be taken in the larger system since the
whole interval is inside the old stay. It reaches the corresponding
internal node there. In detail the lifted run is \(s_x\), since
an extra trailing one could occur only at the last suffix leaf
with \(s=g_p\), ruled out by the root-loop increment. The
remaining ordinary steps reach the first right move closing the
opening at that internal node, by the fixed height offset. Thus
the lifted duration is \(d_y\). The inverse match solves the
same formula backwards, testing the earlier margin. The leaf
containing the opening slot need never be lifted.

## Cost and checks

The [implementation](terminal_recursion_local.py) tries these
translations on shorter names, checking suffix validity recursively.
One can bound the attempted suffix masses independently of the
whole-cycle table. In particular no array of all leaves at a
trial mass is needed. A failure falls back to the [sparse head
rules](terminal-recursion-heads.md). There are at most linearly
many translation trials per key, plus the same disjoint peak
searches as before. Thus the previous conditional work bound
applies including the new validity and clock keys.

For instance, on a fresh count of width 28 with a whole-period
table through mass nine, the eleven cached head operations take
161517 distinct keys without the individual translations. With
them they take 36658 keys and there are 2674 additional suffix
summaries. These figures measure cache keys, which can still
outnumber the period of 7520. They give no asymptotic guarantee.

Run `python3 -m unittest test_terminal_recursion_local` for direct
all-leaf and inverse checks and all-row potential checks through
mass eleven plus packed statistics through width thirty.

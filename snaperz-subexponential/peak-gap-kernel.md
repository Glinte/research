# Portal divisibility at two walls beyond a kernel

Let \(K\) be a [unimodal kernel](unimodal-return-kernels.md),
\(q\) one less than its first positive terminal-one time from
the singleton word, and \(d=2K-1\). These parameters are

| \(K\) | 1 | 2 | 3 | 4 | 8 | 16 |
|---:|---:|---:|---:|---:|---:|---:|
| \(q\) | 0 | 1 | 0 | 5 | 15 | 435 |

Take ordinary width \(k=K+s\), mass \(m=k+b-1\), \(b\ge1\).
The [portal](peak-gap-portal.md) \(Z=(1^{k-2},b+1,0)\)
belongs to the root orbit exactly under the indicated condition.

| \(s\) | Condition |
|---:|---|
| 2 | \(b+1\mid q\) |
| 3 | \(b+4\mid q-1\), or both \(b+4\mid q\) and \(b+1\mid d\) |

In the second row, the alternative requiring two divisibilities
happens only for \(K=3,b=4\). The conditions cover entire mass
families. For instance at width 18 the positive answers are
\(b=2,4,14,28,86,144,434\), and at width 19 they are
\(b=3,10,27,58,213,430\).

The period at all these walls takes at most six reduced returns
using arithmetic on \(O(\log(m+1))\)-bit integers. This gives
constant many integer operations even at arbitrary binary mass.
The proof also gives a polygon model for the ordinary three-cell
sweep and the two reflected operations at that width.

## The reduced reflections

Put \(M=m-K=s+b-1\). On the kernel section write the state as
\((a+K,0^K,z)\), with \(a\ge1\) and \(z\) a word of length
\(s-1\). Deleting the \(K\) zeros and reducing the head by \(K\)
identifies the section with all mass-\(M\) words of width \(s\)
whose prefix masses are at least their lengths.

Write \(A\) for the residual ordinary sweep, \(D\) for its
[particle reflection](family-reversal.md), \(P\) for an ordinary
sweep of just the tail, and \(B\) for reflection of just the tail.
All preserve the indicated prefix inequalities. For reflection
this follows by sampling each particle at its own time since
each rank obeys its own position bound at every time. For the
tail the bound at rank \(j\) is \(a+j-2\), which is preserved
by each tail sweep with the head \(a\) held fixed.

By the [all-suffix return](unimodal-return-kernels.md), after
conjugation by \(P^{K-1}\) the first return acts as
\(P^d A^q E\), with \(E=D B\) and clock \(a+d+q\).
The all-suffix identity and its proof of firstness need only a
positive head, so apply also at excess mass. Conjugate once more
by \(B\) to obtain the product of two involutions

\[
 L S,\qquad L=B P^d,\qquad S=A^q D.
\]

Both conjugations preserve the head, hence the clock. The root
and its [candidate partner](peak-gap-portal.md)
\(X=(k-1,0^{k-2},b)\) are both section states. After reduction
they become
\[
 R_s=(M,0^{s-1}),\qquad X_s=(s-1,0^{s-2},b).
\]
Their tails are fixed by both conjugations, hence also by \(L\).
Thus the portal question asks if the \(LS\) orbit from \(R_s\)
contains \(X_s\). In particular the *first* return gives \(X_s\)
precisely when
\[
 A^q(1^{s-1},b)=X_s
\]
since \(D R_s=(1^{s-1},b)\). This last test holds for every
\(s\ge2\).

At \(s=2\), \(L\) is the identity. Ordinary \(A\) decrements the
head modulo \(M\), using representatives \(1,\ldots,M\). The
image of the root under \(S\) has head \(1+((-q)\bmod M)\).
The reduced period is one if the resulting head is \(M\), two
otherwise. The partner has head one, proving the first row.

## Diagonals of a polygon

Take \(s=3\), \(h=M+2=b+4\), and vertices \(0,\ldots,h-1\).
The state \((a,c,w)\) maps to the diagonal with endpoints

\[
 i=a-1,\qquad
 j=\begin{cases}
 a+c & c>0,\\
 h-1 & c=0.
 \end{cases}
\]

Indeed \(i+2\le j\le h-1\), and \((0,h-1)\) is forbidden by
the second prefix inequality. Conversely \(a=i+1\), with
\(c=j-a\) if \(j<h-1\) and zero otherwise, gives a unique
admissible word after completing the mass.

Ordinary \(A\) subtracts one from both endpoints modulo \(h\).
For \(a\ge2,c>0\) the word becomes \((a-1,c,w+1)\). For
\(a=1\) it becomes \((1+c,0,w)\), and for \(c=0\) it becomes
\((a-1,w+1,0)\). These are the three cases of rotation.

In these coordinates \(D\) is reflection \(v\mapsto h-1-v\)
of both endpoints. For a direct check, creation gives
\[
 D(a,c,w)=
 \begin{cases}
 (w+2,c,a-2)&a\ge2,\ c>0,\\
 (w+2,0,c-1)&a=1,\\
 (1,w+1,a-2)&c=0 .
 \end{cases}
\]
Therefore \(S\) maps each endpoint by \(v\mapsto h-1-q-v\bmod h\),
sorting the two outputs. The involution \(L\) fixes \(i\), and
when \(j=h-1\) it also fixes \(j\). Otherwise the tail mass is
\(N=h-3-i\). Positive \(c\) transforms to \(1+d-c\) modulo
\(N\), represented in \(1,\ldots,N\). In particular \(L\)
sends \(j\) to
\[
 i+2+((i+1+d-j)\bmod N).
\]

## Separating the two diagonals

The root and partner are the diagonals
\(R=(h-3,h-1)\), \(X=(1,h-1)\). Write
\(r=(-q)\bmod h\). If \(r=h-1\) then \(SR=X\), proving
the first alternative for \(s=3\).

For \(0\le r\le h-3\) the interval of vertices
\([r,h-1]\) is reflected into itself by \(S\). The property
of having both endpoints in this interval is preserved also by
\(L\), which leaves the smaller endpoint unchanged. Since \(R\)
has this property, \(r\ge2\) excludes \(X\). At \(r=1\) we
have \(SX=X\), again excluding it. At \(r=0\) we have
\(SR=(0,2)\) and \(SX=(0,h-2)\). The second iterate \(SLSR\)
has endpoint \(h-1\), so is fixed by \(L\). Thus the orbit
retraces at that point. It passes through \(X\) exactly when
\(L(0,2)=(0,h-2)\), equivalent to \(h-3\mid d\).

The remaining case \(r=h-2\) has \(SX=(h-4,h-2)\).
Its tail mass is one with positive first entry. Therefore
\(L\) fixes it, pairing it with \(X\) in an isolated two-cycle.
This proves the test for arbitrary integer parameters \(d,q\).
For the kernel list, when \(q\) is odd, \(h\mid q\) forces
\(h-3\) even, incompatible with \(h-3\mid d\). For \(q=0\)
the stated single exception follows from \(d\in\{1,5\}\).

## A uniform period bound for these walls

For \(0\le r\le h-3\) we have \(SR=(r,r+2)\). The smaller
endpoint of \(LSR\) is still \(r\), so \(SLSR\) has endpoint
\(h-1\) and is fixed by \(L\). As \(LR=R\), the reduced period
divides four. At \(r=h-1\) it is two. At \(r=h-2\) we need
\(h\mid q-2\), \(h\ge5\). For our six kernels this leaves
just the following cycles, obtained by the two endpoint rules.

| \(K\) | \(h\) | Ordered \(LS\) cycle | Sweep period |
|---:|---:|---|---:|
| 8 | 13 | \((10,12),(0,7),(3,7),(3,10),(0,11)\) | 171 |
| 16 | 433 | \((430,432),(0,33),(397,431),(33,432),(397,430),(0,431)\) | 4059 |

The sweep period is always the sum of \(i+1+d+q\) over one
reduced lap since the section returns are first returns.

Run `python -m unittest peak_gap_kernel_test` to check the
[implementation](peak_gap_kernel.py) against ordinary sweeps.
The tests also check the polygon formulas on every diagonal
through size 20, and the arbitrary-parameter portal test on a
grid through size 29. This counting argument covers the listed
walls. Larger residual widths still require control of both
reflections.

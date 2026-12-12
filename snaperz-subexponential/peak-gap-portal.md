# A test for the last two cells on the root orbit

Take the ordinary sweep \(A\) at width \(k\) and mass \(m\ge k\ge2\).
Put \(b=m-k+1\) and write

\[
 R=(m,0^{k-1}),\quad O=(1^{k-1},b),\quad
 Z=(1^{k-2},b+1,0),\quad X=(k-1,0^{k-2},b).
\]

The question is whether the canonical orbit of \(R\) contains the
specific state \(Z\), called the portal here. Write \(p\) for the
primitive period of \(R\). When \(k=m\), membership means that the
largest internal gap is \(m-1\). This extremal gap is possible only
in \(X\), since the first particle is at the origin and a final
particle at site \(m-1\) must be alone there.

## There is only one possible phase

At \(k\ge3\), membership holds precisely when

\[
 p\equiv b\pmod2\qquad\text{and}\qquad A^{(p+b)/2}R=X.
\]

In particular on the diagonal \(k=m\ge3\), this requires an odd
period and specifies the phase immediately after the midpoint.
Even diagonal widths are excluded by the [two sectors](defect-front.md)
as well. The first \(m-2\) ones in \(Z\) prescribe the aligned
sector, where a final pair \((2,0)\) is forbidden.

For the proof use the [all-mass reflection](family-reversal.md)
\(D\), with \(D A=I D\) for \(I=A^{-1}\). The root expansion gives
\(O=A^{m-1}R=D R\). The first \(k-1\) sweeps fill the other sites
with ones, then each additional sweep transports one unit from
the head to the final site. The formula for \(D R\) follows also
by [injection saturation](binary-mass-retiming.md). In particular
\(p\ge m\). Similarly

\[
 D X=A^{k-2}X=Z.
\]

Indeed the lower root of width \(k-1\) expands independently until
the step where its last singleton absorbs \(b\). In the creation
formula \(D(a,z)=J^a(0,Dz)\) the tail of \(X\) is fixed by \(D\),
and the first \(k-2\) injections give ones followed by zero and
the terminal \(b\). The next injection gives \(Z\).

Thus \(X=A^t R\) implies \(2t\equiv b\bmod p\). For \(0\le t<p\)
the only possibilities are \(2t=b\) and \(2t=p+b\). The former
lies on the initial expansion, where \(X\) is impossible. An
occupied terminal at that stage requires all sites positive.

## Extra necessary lower bounds

Let \(H\) be the [erasure time](eroding-prefix-invariant.md)
of \(O_{k-1}=1^{k-1}\), and \(r\) its first positive terminal-one
time under the ordinary sweep at width and mass \(k-1\). For \(k\ge6\)
membership implies

\[
 p\ge\max\{2H+m+k-3,\ m+3k-5+2r\}.
\]

Use the terminal test that the last site has occupancy \(b\).
The domain with every prefix mass at least its length is preserved
by each gate, so the last site has capacity \(b\). The root has a
run of \(m+k-3\) negative tests, from time \(-(k-2)\) to \(m-2\).
At time \(-(k-1)\) the terminal value is \(b\) by the inverse ramp.
At time \(m-1\) the first positive run begins with \(O\) and
has length \(r\) by the independent prefix evolution.

Around \(X\) there is a positive run of length \(2k-4\), from
\(-(k-2)\) through \(k-3\) relative to \(X\). The lower root
evolves independently in each direction until contact. At the
first time in this run the state is \(U_{k-2}\Vert(1,b)\), with
\(U_j=I^j R_j\) the [universal word](reverse-erasure.md) at
equal mass and width \(j\). The preceding inverse step reduces
the last entry by one.

For \(j\ge4\), \(U_j\ne O_j\). Indeed \(U_j\) deletes on every
sweep until empty. No \(O_j\) of width at least four deletes
on all of its first four sweeps. For even \(j\) the first sweep
already fails. For odd \(j\) the first erasure leaves
\((2,0)^{(j-1)/2}\), whose sweep ends in zero when \(j=1\bmod4\).
For \(j=4a+3\) the third erasure leaves \((4,0,0,0)^a\), whose
sweep ends in zero.

Consequently the run around \(X\) differs from the first positive
run. The test at time \(t\) is symmetric under \(t\mapsto m-k-t\)
modulo \(p\), by [particle reflection](crossing-duality.md) at
rank \(k\). The run around \(X\) and the negative run around the
root are each fixed by that reflection. The first positive run
and the last positive run therefore have length \(r\) each and
are distinct, one on each side of the central run. Two intervening
negative tests give the second lower bound.

From \(O\) to \(X\) the elapsed time is
\((p-m-k+3)/2\). The erasing marker of the first \(k-1\) cells
decreases by the end of the first positive run. It remains a
balanced prefix throughout, by the same boundary gate proof as
for equal mass. Since \(X\) has no balanced prefix of length
1 through \(k-2\), the marker must have emptied. This proves
the first lower bound.

## Complete answers for several wall positions

The following formulas hold for every \(m\ge k\) in the stated
families. The weighted question can have positive answers beyond
the small diagonal cases. For instance \((k,m)=(6,9)\) passes
and has period 30.

| \(k\) | Condition | \(p\) | Portal |
|---:|:---|:---|:---|
| 2 | all | \(m\) | yes |
| 3 | all | \(m+2\) | yes |
| 4 | all | \(m+2\) | no |
| 5 | all | \(m+8\) | yes |
| 6 | \(b=1,2,3\) | \(14,29,16\) respectively | no |
| 6 | \(b\ge4\) | \(2m+12\) | iff \(b=4\) |
| 7, 8 | all | \(2m+14\) | no |
| 9 | all | \(m+22\) | no |
| 17 | all | \(m+450\) | no |

Width two is a single cyclic countdown. For \(k=3,4,5,9,17\)
use the [unimodal kernel](unimodal-return-kernels.md) of size
\(k-1\). The \(O\) phase reaches the root after \(r+k-2\)
sweeps, with \(r=2,1,6,16,436\) respectively. Before the
first contact the terminal site stays positive. The subsequent
strict descent reaches zero for the first time at the stated
step, proving the period. For \(k=3,5\) the identity
\(U_{k-2}=O_{k-2}\) puts \(O\) at the start of the run through
\(X\). For \(k=4\) use the parity test, and for \(k=9,17\)
use the second lower bound above.

For the remaining infinite cases the ninth sweep from \(O\)
has a short formula. In the table \(c_1,\ldots,c_4\) are the
first four cells at each time. The rest are the displayed suffix.
At width six assume \(b\ge4\).

| Time | First four | Suffix for 6 | Suffix for 7 | Suffix for 8 |
|---:|:---|:---|:---|:---|
| 0 | 1111 | \(1,b\) | \(1,1,b\) | \(1,1,1,b\) |
| 1 | 2020 | \(b+1,0\) | \(2,0,b\) | \(2,0,b+1,0\) |
| 2 | 1300 | \(b,1\) | \(1,b+1,0\) | \(1,b+2,0,0\) |
| 3 | 4000 | \(b-1,2\) | \(b+2,0,0\) | \(b+3,0,0,0\) |
| 4 | 3100 | \(b-2,3\) | \(b+1,1,0\) | \(b+2,1,0,0\) |
| 5 | 2110 | \(b-3,4\) | \(b,1,1\) | \(b+1,1,1,0\) |

At time six the carry one absorbs the first suffix entry.
The first four cells now have form \((1,1,1,h-3)\), where
\(h=m-4\) at width six and \(h=m-2\) at seven or eight.
The remaining cells are \((0,4)\), \((0,2,0)\), or \((0,2,0,0)\).
The next three sweeps bring this pile to the head and give

\[
 y=A^{m+8}R=(h,0^4)\Vert w,\qquad
 w=(4),\ (1,1),\ (1,1,0)
\]

respectively. None of the intervening states was the root.
Now \(A D w=w\), directly on these three words. For
\(y=(h,0,z)\) with \(A D z=z\), the creation identity gives
\(D y=(1,J^{h-1}(0,z))=A^{h-1}y\). Here leading zeros in \(z\)
are inert. Thus \(p\) divides \(m+h+16\), and \(p>m+8\)
forces equality.

An eligible \(b\) is even. At width six the candidate \(X\)
is tested \(7+b/2\) sweeps after \(O\), during the countdown
from \(y\). Its head there is \(3+b/2\), so only \(b=4\)
works and then \(y=X\). At widths seven and eight the test
is \(8+b/2\) sweeps after \(O\), with head \(k-2+b/2\).
Only \(b=2\) could work, but then \(y\ne X\) by the displayed
suffixes. The three exceptional width-six periods follow by
direct iteration from \((m,0^5)\), and the parity test rejects
all three.

The [implementation](peak_gap_portal.py) includes the wall
formulas and the candidate phase test. Run
\(\texttt{python -m unittest peak_gap_portal_test}\).
The exclusion for every odd diagonal width at least seven remains
open beyond the certified cases.

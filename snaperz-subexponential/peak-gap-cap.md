# Cutting at a single gap bound

Fix an internal rank \(1\le i<n\), and keep \(z_i\le B\) with
\(B\ge1\). On that set there are two permutations. One is the
first return of the ordinary sweep \(A\). The other, denoted
\(A^{[i,B]}\), just suppresses any [gap
gate](facilitated-sweep.md) that would violate the bound.
They differ on a specific set of single-site descents. Their
difference can itself be evaluated with ordinary sweeps on
two independent intervals.

For \(B=i-1\), this reduces to permuting outputs by one tail
sweep. At \(i=n-2\) it gives an all-or-none constraint on the
two candidate witnesses for the capped orbit. Their order
decides the correction to the primitive period and terminal
count.

## A descent out of the domain

Number sites from zero. Write \(L=p_i,\ j=p_{i+1}\) and
let \(y\) be the lower state of the first \(i\) particles
in width \(i\). A crossing occurs exactly when
\[
 j=L+B,\qquad p_i(A_i y)=L-1.
\]
Indeed, up through gap gate \(H_{i-1}\), the upper sweep
follows the ordinary lower sweep unless the last particle
needs to move right and is blocked. The change to gap \(i\)
here is in \(\{-1,0,1\}\). A right move reduces it. A left
move at the bound increases it to \(B+1\), which \(H_i\)
leaves unchanged. Otherwise \(H_i\) also stays within the
bound since it can only raise a zero to one. Each individual
restricted gate is an involution, proving the permutation
claim for \(A^{[i,B]}\).

For a crossing, put \(u=(A_i y)[:L]\) and \(v=x[j:]\).
The word \(u\) has mass \(i\), width \(L\) and last pile
at least two by the incoming descent. Let \(P\) denote
the ordinary sweep on this shorter wall, and take
\[
 t=\min\{a>0:(P^a u)_{L-1}\ge2\},\qquad
 l=\min_{0\le a\le t}p_i(P^a u).
\]
The return exists since \(P\) is a permutation. Write
\(w=P^t u,\ c=A^t v\). The upper first return takes
\(1+t\) steps. Its count of pre-step terminal visits and
its peak gap at rank \(i\) are
\[
 \sum_{a=0}^t (A^a v)_{\rm last},\qquad j-l .
\]
The output starts with \(w\) less one unit at its last cell.
Append the following word, using concatenation for tuples.

* At \(B\ge2\), append \((1,0^{B-1},A c)\).
* At \(B=1\), append \((1+c_0,0,A(c[1:]))\).

To verify this, observe that the initial sweep leaves the
lower part on the wall as \(u\), with suffix \(A v\).
While the next wall end pile is zero or one the gate to
the empty site \(L\) is idle. The suffix evolves independently
since the separation remains at least two. The first end
pile of size at least two sends one unit to site \(L\).
It stays for \(B\ge2\) and pulls in the next pile for \(B=1\).
This gives exactly the outputs and costs above. The parked
suffix always has a positive first cell and can have fewer
particles than sites.

## Relation to the last-particle matching

Use \(d=n-1\) and the maps on \(E\) of
[lower excursion matching](peak-gap-match.md). Define
\(\mathcal T\) on a target \(u\in E\) as follows.
On an incoming hold it fixes \(u\). On an incoming descent
from level \(L\), apply the wall return above to \(u[:L]\)
and restore the trailing zeros. Then
\[
 K\mu=J\mathcal T,\qquad
 I=\sigma^{-1} J\mathcal T\sigma .
\]
Indeed \(A_d\mu u\) for a descent is \(\mathcal T u\)
with a unit moved from \(L-1\) to \(L\). The contact
reflection \(A_d K\) at particle \(d-1\) toggles that
last gap back from one to zero, reflecting the first
\(d-1\) particles by \(K_{d-1}\). For a hold
\(A_d\mu u=u\) and the gap of at least two is unchanged.
Use \(A_d K A_d=K\) and the formula for \(J\).
This isolates all the potentially long time in one query
to an ordinary wall return. At \(L=d-1\) the last pile must
be exactly two, giving the operation \(T_2\) of the
[two-particle section](peak-gap-pair.md).

## Removing the top value

For \(i\ge3\), take \(B=i-1\) and \(r=n-i\). The entire
excluded set is
\[
 X(v)=R_i\Vert v,\qquad v\in C_r .
\]
Indeed \(p_{i+1}\le i\) forces \(p_i=0,\ p_{i+1}=i\).
The unique predecessors and the two outputs are
\[
 \begin{aligned}
 Y(v)&=A^{-1}X(v)=(1,i-1,0^{i-2})\Vert A^{-1}v,\\
 A^{[i,i-1]}Y(v)&=A_i R_i\Vert v,\\
 A X(v)&=A_i R_i\Vert A v .
 \end{aligned}
\]
Here the wall has width one, so \(t=1\). The suppressed
gate leaves the lower unit at site one, as in \(A_i R_i\).
Thus the first return agrees with the capped permutation
except for an output permutation by \(A_r\) on the witnesses,
with cost one extra sweep and \(v_{\rm last}\) extra visits
at \(Y(v)\). The excluded set has Catalan size \(C_r\),
independent of the prefix width \(i\).

For \(r=1\) there is one witness. Its occurrence on the
capped root lap means exactly that the full gap \(n-1\)
occurs on the original lap. Add one to both the period
and visit count in that case.

For \(r=2\) the capped root lap contains **both witnesses
or neither**. In fact the output permutation transposes
the two successors. If the lap had just one witness, this
would merge two cycles and place both \(X(v)\) on the
ordinary root lap. Both tails of mass two are fixed by
\(A D\), contradicting [uniqueness of the opposite head
block](peak-gap-center.md).

In either case, suppose there are hits and let \(a\le b\)
be the first and last hit times, numbered from zero at
\(R_n\) on the capped lap. Write \(v_a\) for the corresponding
first tail and \(V(s)\) for visits through phase \(s\)
inclusive. If the capped period and terminal count are
\(q,w\), the ordinary values are
\[
 p=q+a-b+1,\qquad
 v=w+V(a)-V(b)+(v_a)_{\rm last}.
\]
The ordinary lap follows the capped one through \(a\), inserts
\(X(v_a)\) and resumes at \(b+1\). Without hits the two
laps are identical.

## Checks and scope

Run `python -m unittest peak_gap_cap_test` for the
[implementation](peak_gap_cap.py). The tests check all
crossing and top-value rules through width nine, the matching
identity through lower width nine, and the short-tail
reconstruction through width 26. The wall return or capped
lap may still be long. These identities alone give no
subexponential bound.

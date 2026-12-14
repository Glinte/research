# Paying for releases of large piles

The [four-site drift bound](rank-native-drift.md) can charge a large
pile once when it releases mass, regardless of how long it waits.
At the first three sites the charge is independent of its size too.

Use the same notation and take a cut \(4\le j\le n\). Consider a
finite interval of inverse rows, counting transitions internal to it,
or a whole cycle with wraparound. Write \(F_i=P_i-P_i'\) for the
flux across cut i. Over the transitions under consideration put
\[
  N_i=\#\{F_i\ge B\},\qquad L_i=\#\{F_i=B\},\qquad
  W_i=\sum (F_i-B+1)_+ .
\]
Thus \(N_i\) counts releases from site \(i-1\) when its pile exceeds B.
Use the following constants.

| Trajectory | B | Lag d | Slope c | H | A |
|---|---:|---:|---:|---:|---:|
| Arbitrary | 2 | 6 | 1 | 15 | 22 |
| Alternating native | 3 | 4 | 2 | 40 | 57 |

**Theorem.** The number of failed comparisons
\(P_j(t)\ne P_j(t+d)\) is at most
\[
         d(H+cn)+ dA\sum_{i=j-3}^{j} N_i +cd W_j .              \tag{1}
\]
On a whole cycle omit \(d(H+cn)\). Only \(W_j\) charges for size.

## Extending the potential

When all four piles are at most B use the certified potential
\(D\in[0,h]\) from the drift bound. Otherwise let k be the rightmost
site in \([j-4,j)\) with \(x_k>B\), and set
\[
    M_k=P_j-P_{k+1},\qquad D=H-cM_k,\qquad
    H=h+1+cd(B-1)+3cB .
\]
Then \(0\le M_k\le 3B\) for this choice of k and \(0\le D\le H\).

Put \(s=P_j(t)-P_j(t+d)\). First suppose that in these d transitions
none of the four sites releases a pile above B. Then
\[
               [s\ne0]+cs\le D(t+d)-D(t).                      \tag{2}
\]
Indeed a pile above B persists while it does not release. Its right
neighbor is positive, so the flux just after the pile is \(-1\)
and its size stays fixed or increases by one. This follows directly
from the [inverse rule](local-history.md#1-enough-local-information).

* If the four piles start and end within the cap, persistence puts
  every intermediate row within the cap. The certificate applies.
* If they start within the cap and end above it, then \(s\le d(B-1)\)
  and \(D(t+d)\ge h+1+cd(B-1)\).
* Otherwise fix k from the starting row. The flux after k stays
  \(-1\), giving
  \[
               s=-d+M_k(t)-M_k(t+d).
  \]
  The rightmost pile above B at the end is at k or farther right,
  so \(D(t+d)\ge H-cM_k(t+d)\). Now (2) follows from \(cd\ge1\).

If some large pile releases, add to the right of (2) the penalty
\[
             A+c\sum_{u=t}^{t+d-1}(F_j(u)-B+1)_+,\qquad
             A=1+H+cd(B-1).
\]
The bound follows from \(D(t+d)-D(t)\ge-H\) and the displayed
positive parts bounding the flux above \(B-1\). Each release
appears in at most d comparisons, counting multiplicity even on
short cycles. Sum (2) with the penalties and telescope \(D+cP_j\)
in each lag class to obtain (1). On a cycle translation cancels
the differences exactly.

## Following releases to the right

For \(i<n\) write \(\Delta\) for final minus initial value, zero on
a cycle. There are two useful spatial inequalities.
\[
 \begin{aligned}
    N_i &\le L_i+ N_{i+1}+\Delta[x_i>B],\\
    W_i &\le N_i+ W_{i+1}+\Delta(x_i-B)_+ .
 \end{aligned}                                                    \tag{3}
\]
Indeed an incoming \(F_i>B\) fills an empty site i with \(F_i\)
units, increasing its large-pile indicator by one and its excess
by \(F_i-B\). The indicator and excess can decrease only on a
large release, where they decrease by one and \(F_{i+1}-B+1\)
respectively. Sum these tickwise inequalities.

In particular on a cycle the charge in (1) is at most
\[
           dA\left(\sum_{a=0}^2(a+1)L_{j-3+a}+4N_j\right)+cdW_j .
\]
On an interval add \(6dA\) to this charge for the three inner
indicators, keeping the endpoint term of (1). Thus only releases
of **exactly B** need be counted at the three inner cuts. One
can also iterate (3) all the way to \(N_n=W_n=0\) on a cycle,
obtaining
\[
         N_j\le\sum_{i=j}^{n-1} L_i,\qquad
         W_j\le\sum_{i=j}^{n-1}(i-j+1)L_i .
\]

The [same strip argument](rank-native-drift.md#counting-consequences)
therefore gives a subexponential counter if cuts of spacing \(o(n)\)
including the two exterior cuts can be chosen with
\(L_{j-3}+L_{j-2}+L_{j-1}+N_j=\exp(o(n))\) or smaller at each
chosen interior cut \(j\ge4\), using \(W_j\le nN_j\).
This is a sufficient condition. The estimate alone places no
subexponential bound on the number of releases.

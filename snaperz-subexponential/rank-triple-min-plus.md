# Passing ordinary triples across an arbitrarily wide even strip

Take the inverse packed lap of even width n rooted at time zero.
For an internal cut j let \(P_j\) be the mass before j, and set
\[
 S_j=[x_j>0],\qquad R_j=P_j+S_j,\qquad
 V_j=\Delta R_j,\qquad T_j=S_{j-1}S_jS_{j+1}.
\]
Use cyclic factor score \(E(X)=\max_{k\ge1} N_X(k)/k\), where
\(N_X(k)\) counts different length-k words. This exceeds the
ordinary score by at most one, by counting starts at the seam.

**Theorem.** For \(1\le a<b<n\) let U include the simultaneous
readings \(V_a,T_{a+1},\ldots,T_b\). It may contain other data
on the same periodic lap.
Then
\[
                 E(U,V_b)\le \operatorname{poly}(n)\,E(U)E(T_b).       \tag{1}
\]
The cost has no exponential dependence on the distance traversed.
In particular one can supply \(T_a\) and its reflection in place
of \(V_a\), by the [clock scan](rank-birth-excursions.md#reflection-of-the-choices).
No reflections are required at intervening cuts. In particular
for \(a+2\le h<b\), apply (1) at \(h-1\) keeping all of U.
The readings \(V_{h-1},T_h,T_{h+1}\) and polynomially many
initial choices replay site h by the
[one-step strip rule](rank-triple-stream.md#the-state). Hence
\(E(U,x_h)\le\operatorname{poly}(n)E(U)E(T_{h-1})\).

There is also a version for **sparse ambiguity**. Keep \(T_b\)
in U. For every length and every fixed U word, group occurrences
by starting parity. Suppose at most B offsets in each group have
any variation in the vector \(V_a,T_{a+1},\ldots,T_b\).
Then (1) holds with an extra factor \(1+B\). The set of offsets
must cover variation across the whole group.

For instance if U also contains \(T_{b+1}\) and \(T_r\) for
\(b+1<r\le n\), one obtains
\[
 E(x_h)\le \operatorname{poly}(n)(1+B)E(U)E(T_b)
          \binom{n+r-b-1}{r-b-1},\qquad b+1\le h<r .             \tag{2}
\]
Take \(T_n=0\). This follows by the
[one-step strip replay](rank-triple-stream.md#the-state) from
\(V_b,T_{b+1},T_r\). Only the final strip pays an initial-row
binomial. Thus subexponential scores and ambiguity, with final
strips of width \(o(n)\) covering the targets, suffice for
[the site counter](local-history.md). The growth of these
parameters remains open.

The key distinction from a
[pairwise error bound](rank-triple-chain.md) is a polynomial set
of **common** exceptional times covering every possible initial
row. The reflected triple may change phase between such times.
We handle the phase changes without multiplying the number of
choices at every exception.

## A planar minimum

Write \(H_j=R_j-j-1\), in \([0,n]\) by the Catalan inequalities.
For \(a<j\le b\) the exact recurrence is
\[
 H_j(t+1)=
 \begin{cases}
  \min(H_j(t),H_{j-1}(t+1))&j+t\text{ odd and }T_j(t)=0,\\
  H_j(t)+T_j(t)&\text{otherwise}.
 \end{cases}                                                     \tag{3}
\]
Indeed in the first case the
[monotone split](rank-triple-chain.md#a-split-into-two-monotone-parts)
gives \(R'_j-R'_{j-1}=\min(1,R_j-R'_{j-1})\). In the other
cases \(V_j=T_j\).

Fix a word of the stated drivers and the starting parity.
Draw a vertex for each cut and each row including the final row.
A forward time edge at j has cost \(T_j(t)\) at the internal
cuts and \(V_a(t)\) at a. In the first case of (3) add a
zero-cost edge from the left neighbor on the new row. The
diagram is planar. Let \(C_i(t)\) denote minimum path cost
from cut i on row zero to cut b on row t, infinite if absent.
Then
\[
                    H_b(t)=\min_{a\le i\le b}(H_i(0)+C_i(t)).
\]

Each source stays reachable once it is reachable. When \(i<j\),
\(C_i(t)-C_j(t)\) is nonincreasing while finite. Indeed for
\(t<u\), optimal paths from i to \((b,t)\) and from j to
\((b,u)\) meet, since their left-to-right order reverses or they
share a vertex on row t. Exchange their tails at a meeting to get
\(C_i(u)+C_j(t)\le C_i(t)+C_j(u)\).

Mark each transition on which reachability changes, or any finite
difference crosses or attains or leaves an integer level between
\(-n\) and n. More precisely, for each such level mark changes
of the comparison sign, including equality as a separate sign.
There are \(O(n^3)\) marks by monotonicity. On every other
transition the minimizing source set is unchanged for any fixed
initial heights. If two choices have different winning sources
i and j, then \(C_i-C_j\) lies in \([-n,n]\) since both choices
of heights are in \([0,n]\). It is therefore constant across
the transition. Thus **every** initial row gives the same
\(V_b\) on this transition.

For the version with B exceptions first remove the B variable
driver ticks. Apply the argument anew in each of the at most
\(B+1\) remaining intervals, using arbitrary entering heights.
All variations in \(V_b\) occur on a common set of size
\(O((B+1)n^3)\).

## A mass offset translates the reflected triple

Let \(Y(t)=T_b(-t)\). We show that for each fixed U factor on
\([-3k,4k)\) with an extra \(n+3\) ticks on the left, and
fixed parity, at most \(M=O((B+1)n^4)\) exceptional positions
in \([-3k,4k)\) suffice for the following property.

On any interval I avoiding the exceptions, every pair of starts
s and t in the group admits an integer \(|c|\le n\) with
\[
                     Y(s+u)=Y(t+u-c)\qquad (u\in I).            \tag{4}
\]
Here s and t are origins for the targets on \([0,k)\).
Indeed expand the common set of variable \(V_b\) ticks by
\(n+3\) ticks to the right. Off this expanded set the two R histories
differ by a constant c, taking the second minus the first,
throughout I with the extra left margin. So do the histories of
\(Q(v)=R_b(v)-T_b(v-1)\) with one tick less margin.

The [depth-one rank reflection](rank-birth-excursions.md#reflection-of-the-choices)
gives for integers \(0\le r\le n+1\)
\[
 \begin{aligned}
 [Q(-s-v)<r]&=[Q(s+v-n+r)<r]\\
             &=[Q(t+v-n+r)<r+c]\\
             &=[Q(-t-v+c)<r+c]
 \end{aligned}
\]
for \(v=u-1,u-2\). Thresholds outside ranks 1 through n
are constant. Taking r equal to zero and \(n+1\) places
\(Q(-t-v+c)-c\) in \([0,n]\). The remaining thresholds
identify this integer, so
\(Q(-t-v+c)=Q(-s-v)+c\). Since \(T_b(w)\) tests a strict
rise from \(Q(w+1)\) to \(Q(w+2)\), this proves (4).

## Counting nearby starts when the shifts can change

Fix the U word and parity as above. Put the Y words on
\([-3k,4k)\) at their **first** occurrences in the infinite
periodic extension starting at zero. Group these occurrences
by the bin of k consecutive positions containing the start
of the length-\(7k\) word. There are \(O(E(Y))\) occupied
bins. Indeed except for the first bin, choose one first
occurrence in each occupied bin of one parity. Each gives k
length-\(8k\) windows starting zero through \(k-1\) positions
before it. Those starts are disjoint between selected bins.
All windows are first occurrences themselves since an earlier
copy would move the contained word earlier. Thus they are
distinct and there are at most \(8kE(Y)\). Repeat for the
other bin parity.

Within one bin write F for the origins after moving the Y
words to these occurrences, adding \(3k\) to their starts.
They have diameter less than k. Property (4) still holds
when both arguments lie in the copied words. We prove that
there are at most \(O((1+M)(n+1))\) different central Y words.

Choose a maximal subset of F with mutual distances at least
\(2n+1\). If its size is at most \(100(M+1)\), the bound
follows by counting the points within \(2n\) of each chosen
point. Otherwise let \(p\ge2n+1\) be its smallest spacing,
attained by \(s,t=s+p\). Then \(k>100(M+1)p\).

Consider any length-\(8p\) interval J in the span
\([\min F,\max F+k)\). Choose a point u in the subset so
that \(I=J-u\), enlarged at both ends by \(2n\), avoids the
exceptional positions. The enlarged interval is inside
\([-3k,4k)\). Each exceptional position forbids at most
eleven choices by p-spacing, so such u exists.

Apply (4) first from u to s on \(J-u\). This copies J from
a translate in \(s+I\) with a displacement of at most n from
the unshifted copy. On this enlarged interval apply (4) from
s to t. It gives a period \(q=p-c\) on the copied portion,
hence on J. Indeed two positions distance q apart in the
portion have the form \(s+v,t+v-c\), with \(v\in I\).
All uses of (4) stay in the copied words. In particular
\(p/2\le q\le 3p/2\).

The period q of the first J extends to the entire span.
To extend by one letter at position z let w be the period
found for the length-\(8p\) interval ending at z. Then
\[
               Y(z)=Y(z-w)=Y(z-w-q)=Y(z-q),
\]
using \(w+q<8p\). This proves the extension by induction.
Finally some subinterval of \([0,k)\) of length \(q+2n\)
avoids all M exceptions, since \(k>100(M+1)p\). There every
central word agrees with one fixed central word up to a
shift of at most n. The middle q letters of this comparison
determine the whole q-periodic word. Thus there are at most
\(2n+1\) possibilities in this case.

There were \(O(nkE(U))\) choices for the enlarged U factor
and parity. Multiplying by the two bounds for Y and dividing
by k yields
\[
            E(U,Y)\le\operatorname{poly}(n)(1+B)E(U)E(T_b),
\]
since reversal preserves cyclic scores. The depth-one clock
scan recovers \(V_b\) from \(T_b,Y\) with one initial mass
and a linear margin, costing only another polynomial in n.
This proves (1) and its sparse version.

The [tests](test_rank_triple_min_plus.py) check the minimum
and the direction of translation on packed laps, and the
crossing comparisons on arbitrary gate schedules.

    python3 -m pytest -q test_rank_triple_min_plus.py

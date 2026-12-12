# Internal gaps shared by all larger canonical orbits

Let \(M_n\) be the largest **internal** particle gap on the canonical
orbit of width \(n\), with \(M_1=0\). Use one-based particle ranks,
zero-based sites and \(z_i=p_{i+1}-p_i\). A word of width \(m\)
has the sentinel \(p_{m+1}=m\). A gap is internal exactly for \(i<m\).

Write \(O_n=1^n\), \(R_n=(n,0^{n-1})\), \(A\) for the forward sweep,
\(I=A^{-1}\), \(G\) for [erasure](eroding-prefix-invariant.md) and
\(X_t=A^t O_\infty\) for the right-infinite all-one trajectory.
Since \(A^{n-1}R_n=O_n\), a gap at time \(t\) from \(O_n\) is canonical.

## How much of a row persists?

Set

\[
 m_t(k)=|G^t O_k|,\qquad
 \kappa_t(i)=\min\{k:m_t(k)\ge i\}.
\]

Erasing a balanced prefix gives a balanced prefix of the larger
erasure and of the ordinary sweep. Thus \(m_t(k)\) is nondecreasing
in \(k\) and lies in \([k-t,k]\). The surviving word is a prefix
of both \(X_t\) and \(A^t O_k\). At a cut of width \(m\), particle
\(m+1\) is at site \(m\) in any proper extension, so the sentinel
gap of the surviving word becomes a genuine internal gap. Consequently

\[
 z_i(A^t O_n)=z_i(X_t)
 \qquad(n\ge\max(i+1,\kappa_t(i))).
\]

This threshold is exact for visibility *through the eroding prefix*.
An earlier width might attain the same gap by a different mechanism.

There is a single recurrence for all these thresholds,

\[
 \kappa_0(i)=i,\qquad
 \kappa_t(i)=\kappa_{t-1}\big(i+[X_t[i-1]>0]\big).
\]

Indeed a cut of width \(j>0\) shrinks on step \(t\) exactly when
\(X_t[j-1]>0\). At the boundary the provisional last coordinate of
the swept prefix is zero or one, and stays zero or becomes positive
respectively after seeing the suffix. Of all widths at step \(t-1\),
only \(j=i\) needs this test to decide survival to at least \(i\).
In particular this recurrence uses only the surviving row to update
the thresholds at its ranks.

There is a stronger bound for a large gap. For \(g=z_i(X_t)\ge2\),

\[
 \kappa_t(i)\le i+t-g+1.
\]

The [particle gate](facilitated-sweep.md) at \(i\) toggles only
the gaps zero and one. For a final gap at least two, the new left
particle and old right particle already had this distance before
that gate. The left particle moves at most one, so the gap grows
by at most one per tick above one. The last \(g-1\) rows all have
gap at least two. Such a row has \(p_i\le i-2\), \(p_{i+1}\le i\).
If \(p_{i+1}=i\) the site \(i-1\) is empty. If \(p_{i+1}<i\) there
is a different reason the threshold cannot increase. A balanced
prefix of width \(i\) in the preceding row would yield a balanced
prefix of width \(i\) or \(i-1\) now. The former forces
\(p_{i+1}=i\) and the latter \(p_i=i-1\). Hence \(i\) was already
absent from the image of \(m_{t-1}\) and
\(\kappa_{t-1}(i)=\kappa_{t-1}(i+1)\). In either case
\(\kappa_t(i)=\kappa_{t-1}(i)\). This proves the claimed saving.

## Diagonal reflection of a large gap

Use the [universal words](reverse-erasure.md) \(U_j=I^j R_j\).
For \(1\le i\le j\), put \(t=j+1-i\). Then

\[
 \max(1,z_i(U_j))=\max(1,z_i(X_t)).
\]

Indeed the triangular identity for positions gives
\(p_i(U_j)=p_i(X_t)\) and \(p_{i+1}(U_j)=p_{i+1}(X_{t-1})\).
The latter also holds for \(i=j\) since \(X_0\) is all ones.
The gap of \(U_j\) is precisely the distance just before the
particle gate at rank \(i\) on the sweep to \(X_t\).
It differs from the final gap only within \(\{0,1\}\).

Since \(I^j R_n=U_j\mathbin\Vert R_{n-j}\) for \(j<n\), the largest
internal gap in the first \(n\) inverse sweeps at width \(n\ge3\)
equals the largest \(z_i(X_t)\) over \(1\le i<n\), \(t\ge1\),
\(i+t\le n+1\). Internal gaps in the remaining root suffix vanish,
and the triangle contains \(z_2(X_1)=2\). The threshold result
can certify the same events for much smaller widths.

## A monotone bound computed by one erasure

With an optional horizon \(T\), define

\[
 B_n(T)=\max\big(\{0\}\cup
 \{z_i(X_t):0\le t\le T,\ 1\le i\le\min(n-1,m_t(n))\}\big).
\]

This is nondecreasing in each argument and \(B_n(T)\le M_n\).
For all \(n\le N\) one run on \(O_N\) suffices. For each gap in
each surviving row, keep a witness at its least qualifying width.
Take prefix maxima after the run. The cost is \(O(N(T+1))\)
elementary operations and \(O(N)\) words. There is no bound here
on the number of sweeps needed to reach a desired gap.

Run \(\texttt{python peak_gap.py 32 5000}\) to see each strict
increase, with columns giving the least width, gap, time, rank
and site of the left particle. All these erasures finish by the
given horizon. Thus every canonical width at least 32 has an
internal gap of at least 18.

    2  1   0    1  0
    3  2   1    2  0
    5  4   3    4  0
    8  5   9    6  0
    16 10  23  10  0
    32 18 451  18  0

Run \(\texttt{python -m unittest peak_gap_test}\) to check the
threshold recurrence against individual erasures, visibility in
ordinary trajectories and the triangular identity.

## Larger witnesses by a packed sweep

For a single \(n\), \(\texttt{peak_gap.cpp}\) computes \(B_n(T)\)
and the first witness. For example,

    g++ -std=c++17 -O3 peak_gap.cpp -o /tmp/peak_gap
    /tmp/peak_gap 64 439773
    /tmp/peak_gap 224 8717779

give

    64  22   54479 22  0
    224 33 8717779 98 56

The second event places particles 98 and 99 at sites 56 and 89
in \(A^{8717779}O_n\) for **every** \(n\ge224\).

Use the [erasing binary boundary](eroding-prefix-invariant.md)
\(W(x)1^\infty\), where \(W(x)\) writes \(1^a0\) for each site
of occupancy \(a\). As in the [Fredkin sweep](facilitated-sweep.md),
on three consecutive bits swap the second and third if the first
is one, emit the first bit and slide one step. The output is
\(W(Gx)1^\infty\), so the first \(2n\) bits always suffice to store
the state. Two pending bits and ten fresh bits index a table giving
ten output bits and two new pending bits. Repack consecutive outputs
at offset two for the next sweep. The extra complete block padding
in the input and two implicit ones at the end of each sweep are
valid since every output bit after position \(2n\) is one.

The gap at rank \(i<n\) equals the number of zeros directly following
the \(i\)-th one, including the case of the last real particle
followed by the sentinel. Ones beyond the surviving word have zero
such gaps. Once the record reaches 18, any improvement requires an
aligned all-zero block of ten output bits since each run of 19
consecutive bits contains a full block. Scan only those candidate
rows from then on. This reduces the constant cost of the search,
leaving the same worst-case dependence on time. The unit tests
compare to individual erasures through width 69 at short horizons
and reproduce both larger witnesses.

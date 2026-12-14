# A second support test for gaps of three and four

Take the [binary sections](rank-section-binary.md) of weight
438 with gap sizes **3 and 4**. Allow arbitrary first and
last gaps. Keep the sole-discharge assumption on site 17
including the joins. Write N for the total number of entries
and n for the width of the physical Catalan trajectory.

**Theorem.** If \(N\ge442(n-17)+584\), one of the following
holds on the **entire** list.

* Every section is identical, with both endpoint gaps short.
* Both endpoints of every section are long. The list is a
  segment of a periodic sequence of complete sections whose
  period contains at most \(n-17\) gap entries.

The proof gives a delay \(74\le s\le n-17\). In particular
the [short-delay branching](rank-section-endpoints.md#genuine-branching-in-the-words)
at delay ten cannot continue on a physical trajectory. A
period linear in n can itself carry linear information, so
the theorem leaves the number of possible periods open.

## What survives at the stopping site

Mark long gaps, forcing an extra mark at the first position
for Z and at the last for Y whenever necessary. Number gaps
from zero. The [first test](rank-section-binary.md#two-marker-words)
gives \(Z_{k+s}=Y_k\) for \(0\le k<N-s\). We use the
physical stopping site in that proof for one more test.
The [threshold argument](rank-schedule-period.md#following-a-threshold-to-the-right)
starts at site 18, makes \(s-2\) successful moves and then
finds a site with empty right neighbor at the start of every
run. The list cannot run out first under the length hypothesis.

At this site the runs indexed \(s\le k<N\) have a single
initial tick without a left neighbor. Indeed this holds on
the initial list and after every successful move. With
length m and entering pile \(m^*-1\), they satisfy
\[
 m_k=x_k-1+30[k\text{ first}],\qquad
 m^*_k=x_{k-s}-1+30[k-s\text{ last}]
\]
for gap sizes \(x_k\). The conditions \(m_k>2\) and
\(m^*_k>2\) agree and mean \(Z_k=1\).

On the next site to the right a run occurs precisely at
these marked indices. The first tick of the stopping run
sends \(m^*_k-2\) there. The stopping pile then stays
one, so its drop sends nothing. The new run has length
\(m_k-2\) and collides from its first tick. Its own right
neighbor is initially present exactly when \(m_k>3\), and
is present just after its drop exactly when \(m^*_k>3\).
That support cannot change until the next such run starts
because its left neighbor is absent. This argument also
allows an exterior zero bit at the right boundary.

Consequently whenever \(k<l\) are consecutive Z marks with
\(k\ge s\),
\[
             [k-s\text{ last}]=[l\text{ first}].              \tag{1}
\]
Here the sizes three and four matter. Only the special
endpoints can exceed three in the two length lists.

## Aligning complete sections

Let \(f_0=0<f_1<\cdots<f_q=N\) be the section boundaries.
Write \(m'_j=f_{j+1}-f_j\) for the number of gaps in
section j, \(L_j\) for its long count, \(a_j\) for the
number of leading zeros of Y there and \(b_j\) for the
number of trailing zeros of Z. We have
\[
        110\le m'_j\le146,\qquad 3m'_j+L_j=438 .
\]
Use all consecutive indices \(j=1,\ldots,J\) satisfying
\(f_j+s+a_j<N\). By the first test, \(f_j-1+s\) and
\(f_j+s+a_j\) are consecutive Z marks. By (1) the second
starts a section. Consecutive j give consecutive such
starts, since any intervening start would require another
last position in the preceding Y interval by (1). Thus
for one fixed \(K\ge1\),
\[
           f_{j+K}=f_j+s+a_j,\qquad b_{j+K-1}=a_j.           \tag{2}
\]
Between two successive starts the number of Z marks in
section \(j+K\) equals the number of Y marks in j. Indeed
the corresponding Y interval omits only leading zeros
from j and adds only leading zeros from the next section.
Each count is the actual long count plus zero or one.
The long counts are congruent modulo three, so
\(L_{j+K}=L_j\) and \(m'_{j+K}=m'_j\) for \(1\le j<J\).
Subtracting adjacent equations (2) gives \(a_{j+1}=a_j\).
Write a for their common value.

The interval of complete sections
\([f_{1+K},f_J)\) has \(a_j=b_j=a\) throughout.
Its length is at least \(N-2s-584\ge440s\). Indeed
\(f_{1+K}\le s+292\) and \(f_J\ge N-s-292\), the latter
by maximality of J or the end of the list. These bounds
also show there are enough indices for the comparisons.

If \(a>0\) the endpoints in this interval are all short.
The [integer phase proof](rank-section-binary.md#an-integer-phase-for-each-marker)
now forces identical sections there, since \(C=439\).
Their periodic continuation satisfies the first test
everywhere because the overlap covers an entire period.
If \(a=0\) both endpoints are long, so Z and Y are
the actual long indicators and have period s on this
interval. Equation (2) gives complete periods of length s
between section boundaries, so again we can continue
periodically by whole sections.

## Extending to the two ends

In the common interval \(s+a\ge m'_j\) by (2). If a
section is all short then \(a=m'_j-1\). Its next boundary
is strictly before the boundary at distance \(s+a\), since
\(s\ge2\). Thus \(s-1\ge110\). Otherwise the a leading
and trailing short gaps are disjoint, giving
\[
       438\le 4m'_j-2a\le2m'_j+2s,\qquad m'_j\le145 .
\]
Either way \(s\ge74\).

Given the previous s Y bits at a boundary, even the **last**
section is now unique. In the
[queue calculation](rank-section-endpoints.md#testing-a-queue)
the two choices of first gap change one entry in every s
until one list ends. The long-first list would reach 438
first, with at most 145 gaps. The short-first list would
then lack at most \(\lceil145/s\rceil\le2\), too little
for another gap. This does not need the next start bit.
Reversal gives the same uniqueness from s following Z bits.
Apply it from the long common interval toward both ends,
comparing with the periodic continuation. This proves the
theorem.

Run [rank_section_endpoints_physical.py](rank_section_endpoints_physical.py)
to check the support comparison on Catalan cycles through
width nine and packed laps through width 30. Both delay-ten
loops fail the second test, while the two endpoint types
have periodic examples passing both word tests.

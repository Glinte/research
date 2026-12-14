# A physical suffix forces identical sections in a binary family

Consider a consecutive list of the length-468 sections in the
[open obstruction](rank-triple-section.md#A-compulsory-bit-at-the-first-differing-gap).
At each visit the head is 18 followed by sixteen zeros.
Use the [section gap list](rank-section-capacity.md#a-list-of-hole-gaps)
from \(-2\) through the holes of B to 436. Impose these conditions.

* The gap sizes are \(h,h+d\), with \(h=3\) or \(4\) and a fixed
  positive integer d. The first and last gap of every section are
  short. Consecutive long gaps are allowed.
* On site 17 every occupied run between successive marked vacancies
  has just one discharge, at its drop. This includes the run through
  the 31-tick wait for site 16 at the join. Equivalently site 18 has
  no extra holes in that run. Use the vacancy at offset \(-16\) of
  the first section to start the observation.

**Theorem.** On an inverse Catalan trajectory of width \(n\ge19\)
with the stated section behavior let N count gap entries, summed
over the list. Put \(C=438+d\). Either
\[
                        N<(C+1)(n-17)
\]
or **all sections have exactly the same gap list**. The hypothesis
at the join is automatic for the moving zeros in the open example.
It is an additional condition on actual trajectories.

Thus the exponential family with \(h=2+d,\ d=1,2\) cannot be
realized over a long interval of a real extender, regardless of
the order of its programmed loops or the starting row of the
physical suffix. This conclusion needs no packed reflection.
For example at \(d=2\) every block of
\(\lceil441(n-17)/73\rceil\) such sections is constant, since
each needs at least 73 gaps. All words wholly inside runs this
long have only a bounded number of possibilities at any given
length in the site-17 mask. Indeed each is a factor of a
468-periodic mask, with a fixed finite set of possible periods
as words. This does not control the number or ordering of
shorter stretches, or sections outside the family.

## Two marker words

Index the gap entries by \(k=0,\ldots,N-1\). Write \(x_k\) for
their sizes and set
\[
    Z_k=[x_k>h\ \text{or first in section}],\qquad
    Y_k=[x_k>h\ \text{or last in section}].
\]
There is a single delay
\[
       2\le s\le n-17,\qquad
       Z_{k+s}=Y_k\quad(0\le k<N-s).                            \tag{1}
\]
If \(N\le2\) this is vacuous. To prove it, let
\(t_0,\ldots,t_N\) be the actual vacancies of 17 starting with
the preceding final drop of 16. In a section starting at S
these are \(S-16\), the interior times \(S+16+z\) for the
holes z of B, and \(S+452\), shared with the next section.
Use the [fixed timing of site 16](rank-charge-seventeen.md#a-delimiter-visible-in-the-collision-bit).
The spacing corresponding to entry k is
\[
             t_{k+1}-t_k=x_k+30[k\ \text{first}].
\]
The pile at 17 on the final occupied tick **before**
\(t_{k+2}\), for \(k+2\le N\), is
\[
                        x_k-1+30[k\ \text{last}].              \tag{2}
\]
Indeed the hole ending gap k receives \(x_k-1\) particles
from 16 on an interior birth, followed by immediate collisions.
At a section end the pile on 16 at offset 452 is \(x_k-1\),
so 17 receives \(x_k-2\). It gains one on each of 31 ticks
before its left neighbor returns, since no other discharge
occurs. This proves (2). All these entering piles are positive.

Site 18 is empty at \(t_k-1\), just before each marked vacancy
of 17. For \(2\le k<N\) it has a run starting at \(t_k\)
and ending at \(t_{k+1}-2\), with a single absent left
neighbor at the start. In fact (2) ensures a positive transfer
at its birth, and the sole-discharge assumption forces the
remaining occupied ticks. Its length m and its entering pile
plus the one tick of absence, \(m^*\), therefore satisfy
\[
  m_k=x_k-1+30[k\ \text{first}],\qquad
  m^*_k=x_{k-2}-1+30[k-2\ \text{last}].
\]
Both are at least \(h-1\). Apply the
[threshold theorem](rank-schedule-period.md#following-a-threshold-to-the-right)
with \(r=h-2\) on this list at site 18. For a common delay
\(0\le D\le n-19\) the tests \(m^*_k=h-1\) and
\(m_{k+D}=h-1\) agree wherever both occur. Complementing
the tests gives (1) with \(s=D+2\). The successful moves
inside this delay also satisfy the
[exact mass constraints](rank-section-current.md).

## An integer phase for each marker

We prove the stronger word statement that \(N\ge(C+1)s\)
in (1) forces identical sections. List the positions of ones
in Z and Y as \(\xi_0,\ldots,\xi_{T-1}\) and
\(\eta_0,\ldots,\eta_{T-1}\) in increasing order. The counts
agree because each section has one extra mark added to its
long gaps in either word. Put \(B_t=1\) if \(\xi_t\) begins
a section. For \(1\le t<T\)
\[
                     \eta_{t-1}=\xi_t-B_t .
\]
Indeed the mark at the start is moved to the last position,
one before the next start.

Let \(Q+1\) be the number of Z marks before position s. This
includes \(\xi_0=0\). Matching the marks in (1) gives
\[
                 \xi_{t+Q}=\xi_t+s-B_t,\qquad 1\le t<T-Q.       \tag{3}
\]
Here \(Q\ge1\). Otherwise (3) at \(t=1\) contradicts
\(s\ge2\), and there are at least two sections by the
length assumption.

Put
\[
                 y_t=h\xi_t+d t,\qquad A=hs+dQ .
\]
These coordinates increase strictly. Counting each Z mark as
an extra d units makes the total size of each section exactly
\(C=438+d\). Hence \(B_t=[C\mid y_t]\), and every multiple
of C from zero up to the start of the final section occurs.
Distinct coordinates differ by at least \(h+d\). In particular
residues \(1,\ldots,h\) and \(-1,\ldots,-h\) modulo C
are forbidden, including beside the final endpoint. By (3)
\[
                   y_{t+Q}=y_t+A-h[C\mid y_t].                \tag{4}
\]

## Only one orbit of phases is possible

On residues modulo C consider \(f(u)=u+A-h[u=0]\). It is
injective on the allowed residues, since its only possible
collision would pair zero with \(-h\). Start the Q chains
of (4) at indices \(1,\ldots,Q\), omitting index zero.
Each chain contains at least \(C+1\) entries. Its initial
position \(\xi_t\) is below s, and positions advance by
at most s. Also every final position is at least \(N-s\),
since (1) puts the last \(Q+1\) marks of Y in the last
s positions and \(\xi_t\ge\eta_{t-1}\). The claimed length
follows from \(N\ge(C+1)s\).

Consequently every chain follows a cycle from its first
entry. A repeated residue exists, and injectivity permits
cancelling the steps preceding a repetition. Some chain
contains a section boundary, so there is a cycle through
zero of length p. Now \(pA\equiv h\bmod C\), giving
\(\gcd(A,C)\mid h\). A cycle avoiding zero would be a
whole coset under addition of A. It would contain a residue
from 1 through \(\gcd(A,C)-1\), which is forbidden. Thus
all Q chains run on that **same** cycle.

For every available interval of pQ consecutive indices
starting at \(t\ge1\) each cycle residue occurs Q times.
Whenever also \(t+pQ<T\), (4) gives
\[
                        y_{t+pQ}=y_t+pA-h.
\]
Use \(t=1\) here. The half-open coordinate interval from
\(y_1\) to \(y_{1+pQ}\) contains exactly Q multiples of C
because none is skipped. Its length is a multiple of C,
so \(pA-h=QC\). It has exactly Q available integer positions
for each cycle residue. All are occupied. Translating by
\(QC\) now shows that **every** available position of each
cycle residue between \(y_1\) and \(y_{T-1}\) is occupied.
No other residues occur.

Hence all sections except possibly the first and last are
identical. Within each one the marker coordinates have the
same offsets from its starting multiple of C. Differences
of successive coordinates, including the next boundary,
give differences of gap indices by subtracting d and
dividing by h. The markers after the first are precisely
the long gaps.

## Recovering the ends

Each section contains at most \(b=\lfloor438/h\rfloor\)
gaps. The identical interior has length at least
\(N-2b\ge s+b\). Its periodic extension therefore satisfies
(1) everywhere, since the overlap sees every phase of its
period. The observed list agrees with this extension right
through the two ends. To advance one entry, the previous
gaps determine whether it is first by the sum modulo 438.
If first it is short. Otherwise use the earlier Y bit in
(1) to learn whether it is long. Working backwards, the
following gaps similarly detect the last entry, and the
later Z bit gives every other entry. Starting from a known
section boundary in the interior proves agreement. Since
both outer ends are also boundaries, all complete sections
are identical.

The [delay test](rank_section_binary.py) computes the least
possible delay in linear time by prefix matching. Its
[checks](test_rank_section_binary.py) include a direct
calculation on physical Catalan rows for both thresholds,
finite phase tests and constant sections satisfying (1).
The word argument uses no prohibition on consecutive long
gaps.

    python3 -m pytest -q test_rank_section_binary.py

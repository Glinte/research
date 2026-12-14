# When the six extra particles run independently

Use the ordinary all-one trajectories \(O_j(t)=A_j^t(1^j)\)
with common time zero. Say there is a **balanced match** at
time t for widths m and \(n=m+k\) when the first m sites
of \(O_n(t)\) equal \(O_m(t)\). This pins down the whole
occupancy at those sites. The k remaining sites form a
Catalan row.

At widths **146 and 152** the first 145 particles agree for
[at least three billion steps](rank-shadow.md). There is a
simple reason for almost all of the agreement. From time
3618 onwards the full trajectory splits into the width-146
trajectory and a **14-step cycle** at width six. This split
lasts until the next visit to the last site at width 146.
The smaller trajectory can still be expensive to compute.

## Every long match starting in the first 5118 rows

**Theorem, computer assisted.** For \(m\ge3,\ k\ge1\) these
are all maximal balanced matches of more than 500 rows with
starting time \(0\le t\le5117\). Here \(j\ge0\). Length
counts rows starting with t, so the first failure is at t
plus the length.

| m | k | Start | Length |
|---:|:---|---:|---:|
| \(52+32j\) | 9 | 432 | 1234 |
| \(50+32j\) | 4, 6, 7, 12 or at least 14 | 434 | 1402 |
| \(82+32j\) | 6 | 2026 | 1402 |
| 82 | 6 | 3618 | 1402 |
| \(114+32j\) | 6 | 3618 | at least 1500 |

In the last row the suffix always starts at \(w=(5,1,0,0,0,0)\).
The exact lengths at 114 and 242 are 98218 and 296924.
This statement allows arbitrary earlier disagreements.

**Proof.** At a match, reversing one sweep preserves the
match if the smaller last site is zero. Indeed the inverse
sweeps the suffix first and the boundary gate fixes any pair
with left coordinate zero. If the smaller last site is one,
the suffix has a positive head after its inverse sweep, so
the inverse boundary gate pulls mass into the prefix. This
breaks the match. Consequently we only need to test starts
at visits to the last site, including time zero.

Write \(g>0\) for the next positive terminal time from the
smaller row at a start, and v for the suffix there. Then
\[
           O_n(t+i)=O_m(t+i)\Vert A_k^i v,\qquad 0\le i<g.
\]
Until the last tick the left output at the boundary is zero.
On step g the terminal singleton pulls the nonempty suffix
head. Thus g is exactly the length of the match. In particular
one can record all matches by checking the larger rows only
at the smaller terminal visits.

Use the [eroder certificate](rank-shadow.md#why-the-finite-comparison-suffices)
through time 5117. For \(m\ge130\) increasing both widths by
32 preserves the test at each time, the smaller terminal bit
and the entire suffix at a match. Indeed the driven words
to the right of the common eroding prefix are unchanged, and
the smaller one contains the last site. Reduce m to at most
161. For \(n\ge224\) the first m sites coincide with those
at width 224 since its eroder still retains 192 sites.
This suffices for the match and length tests. The six-site
suffix in the last row is checked before any such truncation
in n is needed.

The [checker](rank-shadow-gap.cpp) certifies 478 long matches
on the finite rectangle and checks the table exhaustively.
For matches still open at the horizon, those with at least
501 observed rows all start at 3618. Every other open match
has \(m<130\), so no width translation affects the smaller
row. The checker continues these smaller trajectories to
verify that their matches last at most 500 rows. It also
checks the two stated exact long gaps separately.

    g++ -std=c++17 -O3 -Wall -Wextra rank-shadow-gap.cpp -o /tmp/snaperz-balanced
    /tmp/snaperz-balanced

## A period and visit count from a shorter pair of totals

This test allows **different phases** on the two packed laps.
Take any parities and \(2\le m<n,\ k=n-m\). Now s and r
count ordinary sweeps **from packed** at widths m and n.
Suppose
\[
 A_n^r R_n=u\Vert v,\qquad
 u=A_m^s R_m,\qquad u_{m-1}=1,\qquad
 2s<p_m,\quad 2r-k<p_n,\quad r\ge n-1.
\]
Let g be the first positive terminal time from u. Count
terminal visits in a full lap by \(V_m,V_n\), and count
through times s and r respectively by c and b.

At smaller width there are just two possibilities.
\[
 \begin{array}{ll}
 V_m=2c & p_m=2s+g,\\
 V_m>2c & p_m\ge 2(s+g).
 \end{array}
\]
At larger width the exact test is
\[
\begin{aligned}
 p_n=2r-k+g
   &\quad\Longleftrightarrow\quad
     V_m=2c\ \text{ and }\ A_k^{g-1}v=D_k v,\\
 \text{otherwise}\quad & p_n\ge2(r+g)-k.
\end{aligned}
\]
Here D is [particle reflection](family-reversal.md).
Thus, given just \(p_m,V_m\), we can test the first
alternative without a search inside the long gap. On
success the larger **visit count** for \(g>k\) is
\[
              V_n=2b+\sum_{i=1}^{g-k-1} (A_k^i v)_{k-1}.
\]
For \(g\le k\) the known initial segment already covers
the midpoint. Count visits before it twice and a visit
exactly at it once. In both cases \(\epsilon_n=V_n\bmod2\).

### Why the test works

The smaller terminal visits are symmetric about \(p_m/2\).
The visit at s has its partner at \(p_m-s>s\). These
are consecutive exactly when there are no other visits
between them, or equivalently \(V_m=2c\). Otherwise the
first intervening visit is at or before the midpoint.

At larger width track the **m-th particle** reaching
site \(m-1\). Its first two visits from r are r and
\(r+g\), by independence until the last step. On that
step the smaller terminal singleton pulls the suffix head
without displacing the m-th particle. The [rank reflection](rank-shadow.md#a-congruence-test-from-one-rank)
pairs a visit at time t with one at \(p_n+k-t\). Thus
\(r+g\le p_n+k-r\). Strict inequality makes the reflection
of \(r+g\) another visit strictly after r, so
\(r+g\le(p_n+k)/2\).

To test equality apply the [balanced-cut identity](peak-gap-reflect.md#two-words-sharing-one-particle)
at \(u\Vert v\). The row at \(p_n+k-r-1\) is
\[
     D_n A_n^m(u\Vert v)=(A_m^{-1}K_m u)\Vert D_k v
\]
where \(K_m\) is contact reflection. Compare with the
row at \(r+g-1\), which is
\(A_m^{g-1}u\Vert A_k^{g-1}v\). The dates coincide exactly
when the rows do, since their difference lies in
\([0,p_n)\). Equality of the prefixes says \(A_m^g u=K_m u\),
or \(s+g=p_m-s\) by the same reasoning. This is the
terminal-start case of the [two-endpoint test](carry-return-centers.md).
It also works with the actual next terminal row if the
shorter totals are unknown.

Finally the larger **last particle** has its own reflection
\(t\mapsto p_n-t\). On success, for \(g>k\), its times
through r and from \(p_n-r\) on give two disjoint copies
in the cyclic lap. The open interval between them has
length \(g-k-1\), covered by the autonomous suffix.

### Cost and examples

The [implementation](rank_shadow_gap.py) reads the two
initial segments and checks the time inequalities by direct
sweeps. It stops the suffix computation at its first
repetition or after g observations. With the shorter totals
given, the bit work is at most
\[
             \operatorname{poly}(n)(1+r+s+\min(g,4^k)).
\]
For \(k=o(n)\) and subexponential r and s this extra work
is subexponential. Getting the shorter totals is a separate
cost. An unsuccessful test leaves the later period to find.

For instance width 16 has period 466 and two terminal visits.
With \(s=15,\ r=19,\ n=20\), the smaller gap has length 436.
The test gives period 470 and 73 terminal visits at width 20.
At widths 8 and 15 there is a match at \(s=7,\ r=108\)
giving period 225 and 40 visits at width 15.

    from rank_shadow_gap import Match, Totals
    match = Match.read(16, 20, 15, 19)
    print(match.transfer(Totals(466, 2)))

## The six-particle formula

For \(m=114+32j,\ n=m+6\) use the match at all-one
time 3618. Thus \(s=m+3617\) and \(r=s+6\).
The time inequalities follow from the
[period bound](carry-return-layers.md) through width
5376 and the [erasure delay](clock-lift-growth.md) above it.
Here \(c=394,\ b=349\), by the same finite comparison
and invariance of the terminal bits under the width shift.
In the six-site cycle from w the terminal visits are at
residues 4, 6, 8 modulo 14, and \(D_6 w=A_6^3 w\).
Hence the first alternative at larger width holds exactly
when
\[
              V_m=788,\qquad p_m\equiv 2m\pmod{14}.
\]
Indeed the gap in that case is \(g=p_m-2s=14z+4\).
The resulting formulas are
\[
 \begin{aligned}
 p_n&=p_m+6,& V_n&=698+3z,&\epsilon_n&=z\bmod2.
 \end{aligned}
\]
In each of the z periods of the suffix all three terminal
visits fit before offset \(g-6\). If the test fails then
\(p_n\ge 2(s+g)+6\). This only addresses the pair of
returns centered in this gap. It does not exclude matching
prefixes later in either lap.

### What three billion steps imply

From the width-146 row at \(s=3763\), the
[event search](event-clock.md) sees no terminal hit for
2999996382 steps. The next hit is at an even distance by
the even-sector parity. Therefore
\[
 g\ge2999996384,\qquad p_{146}\ge3000003910,\qquad
 p_{152}\ge3000003920.
\]
The last bound rounds g up to residue 4 modulo 14 in the
first alternative. Unless the two conditions above hold,
\(p_{152}\ge6000000300\). The gap bound alone explains
the [long agreement](rank-shadow.md) from time 3618
through time 3000000001 inclusive.

    g++ -std=c++17 -O3 -march=native event_clock.cpp -o /tmp/events
    python3 rank_shadow_gap.py 146 /tmp/events 2999996382
    python3 -m unittest rank_shadow_gap_tests

The event search still scans the certified interval. The
[tests](rank_shadow_gap_tests.py) check every eligible
phase pair through width 21, both endpoints of the gap,
the suffix calculation including a length above \(2^{60}\),
the finite classification, and the two exact gaps at 114
and 242. The long cap is a separate run.

A [further split inside width 146](terminal-growth.md#long-independent-intervals-in-the-six-particle-family)
excludes a midpoint through a later threshold visit. It raises
the bounds to \(p_{146}\ge7280178112\) and \(p_{152}\ge7280178126\).
At widths 146 and 178 the condition \(V_m=788\) is [equivalent
to a two-step completion cycle](terminal-growth.md#detecting-788-visits-by-counting-completions).

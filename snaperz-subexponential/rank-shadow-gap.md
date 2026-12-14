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

# How long do the first m minus one particles agree?

Compare two packed laps just as each reaches its all-one phase.
The widths are m and \(m+k\), with \(m\ge3\) and \(k\ge1\).
Write \(L(m,k)\) for the first positive sweep when their first
\(m-1\) particle positions disagree, using infinity if absent.

Keeping all m positions gives the uniform bound
[919](all-one-projection.md). Dropping just the last comparison
can preserve agreement for **millions** of steps. For example
at \((m,k)=(50,19)\) rank 50 first disagrees on step four.
It differs on 11989 isolated outputs before rank 49 first
disagrees on step 366649. This explains the shared segment in
the [one-site phrase scan](rank-gap-phrases.md#measurements-on-the-packed-lap).
With all-one time zero, the first 40 positions there agree
throughout the larger interval of outputs 0 through 366648.

## Classification from the all-one phase

**Theorem, computer assisted.** The following table is exhaustive
for \(L>5117\). The cap is sharp on the remaining pairs since
\(L(82,6)=5117\).

| m | k | L |
|---:|:---|---:|
| 50 | 4 | 73079 |
| 50 | 6 or 7 | 73065 |
| 50 | 12 or any \(k\ge14\) | 366649 |
| 66 | 12 | 366883 |
| 114 | 6 | 101933 |
| \(146+32j,\ j\ge0\) | 6 | greater than 5117 |

In particular for **every** added mass except six, 366883 is
a uniform upper bound. The last row is unresolved in general.
For example \(L(146,6)>5000000\). These times measure a common
history, not a return. Both systems are evolved cyclically
without stopping at a packed state.

There is also a finite rule for all the short cases. Put
\(f(m,k)=\min(L(m,k),5118)\). Then
\[
 f(m,k)=f(m',\min(k,38)),\qquad
 m'=\begin{cases}
     m & m<99,\\
     99+((m-99)\bmod 32)&m\ge99.
     \end{cases}
\]
Neither the onset 99 for step 32 nor the tail cutoff 38 can
be decreased, as seen at \((98,12)\) and \((18,37)\) respectively.

## Why the finite comparison suffices

Use the all-one eroder G, which sweeps then deletes a terminal
singleton if there is one. Direct checks at \(T=5117\) give

* initial widths 128 and 160 delete on **exactly the same
  sweeps** through T, retaining widths 96 and 128,
* width 224 retains width 192.

Thus for \(m\ge130\) inserting 32 ones in the initial prefix
of 128 ones preserves the comparison through T. In detail the
[moving prefix identity](wall-window.md#moving-the-insertion-through-time)
writes each trajectory at any time up to T as the eroded prefix
followed by a word driven by its deletion bits. In both tests
the two trajectories share the eroded prefix. The driven words
for m and \(m+k\) are unchanged on passing to \(m+32\) and
\(m+32+k\) since both drivers are unchanged. The retained
prefix has 32 extra particles and 32 extra sites. Hence the
number of positions compared in the driven words stays the
same and their common translation is immaterial.

This reduces m to at most 161. For \(m+k\ge224\) the first
\(m-1\) positions are identical to those from width 224
through T by [prefix coupling](eroding-prefix-invariant.md#2-prefix-coupling).
Indeed the common eroded prefix retains at least 192 positions.
The resulting 22578 finite comparisons give the stated table
of exceptions through T, and verify both shorter cutoffs in
the formula for f. Only rank \(m-1\) needs checking, since each
earlier particle sees at most one position farther right on
the input to a [rank sweep](rank-history.md#result).

For the longer comparisons at m equal to 50, the eroder at
width 64 retains 56 particles through step 366649, so k
equal to 14 covers every larger k. All other exact entries
come from individual comparisons. This leaves just the last
row for a possible unbounded family.

The [certificate](rank_shadow.cpp) verifies the erasures, the
full finite comparison, all exact long cases and the rank 50
mismatch count at width 69. The optional arguments run a
single pair up to a stated horizon. Output is the first
failure time capped at horizon plus one, then the number of
discrepancies at rank m and their longest run **strictly before**
failure within the horizon. These scans are literal and pay for
the observed length.

    g++ -std=c++17 -O3 rank_shadow.cpp -o /tmp/snaperz-shadow
    /tmp/snaperz-shadow
    /tmp/snaperz-shadow 146 6 5000000

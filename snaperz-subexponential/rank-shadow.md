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

## Continuing through a failed comparison

The [counter](rank_shadow.py) uses one smaller system to predict
many successive intervals on **the same** larger packed orbit.
It accepts an optional choice of m in \([2,n]\). Without a choice
it uses \(\max(2,n-2)\) for \(n\ge2\). This is an example of a
cut policy. No optimization claim is made for it.

Start at the all-one phase and put \(b=m-1\). Predict the next
positions of the first b particles by sweeping just the first m
in isolation. Let X denote rank b of the prediction. Supply its
four [motion symbols](rank-history.md#result) to a machine
holding the true positions of ranks b through n. Up to the first
failure the only possible first difference is at b. The input
position of b and its updated predecessor match. Thus

* a left move U or a free stay F is always correct,
* a right move D requires a split from the true rank m,
* a blocked stay J requires a tie with that rank.

On success advance b as predicted and sweep the rest with
this updated left neighbor. Keep the parity of visits to
site \(n-1\) and stop on position zero of rank n. At a failed
prediction read the smaller state **before** the disputed
step, replace ranks m onward by the true tail, and execute
one ordinary full step. Start a new forecast there if the
return has not occurred. The initial ramp contributes
\(n-1\) steps and one visit to site \(n-1\). The
[ordinary parity formula](counting-results.md) gives the
physical count. The one-particle case is immediate.

### One bit per step at even widths

When m and n are both even the machine can instead read just
the **directions of the smaller system's last particle**.
This also gives an exact description of the failure event.

Take any row in an [alternating sector](defect-front.md).
Good pairs start at parity h, equal to one minus the head
occupancy modulo two. For the m-particle prediction round
the true position y of rank m **up** to parity \(1-h\),
calling the result Y. Leave earlier ranks unchanged.

This is an m-particle row in the same sector. Indeed if y is
a right cell, truncating there leaves an even mass through it.
The last good pair is still either zero followed by an even
occupancy, or two odd occupancies. A head outside the pairing
has even mass. If y is a left cell, truncation through rank m
puts a positive even number there. Moving its last particle
to the right restores two odd occupancies. In this case rank
\(m-1\) is also at y, so \(y+1\le m-1\). The procedure applies
at every phase and uses no information about future positions.

On the isolated row Y moves by one at every step. Write
\(Y'\) for the next position. The new X is \(\min(Y,Y')\)
by the last [rank gate](native-arch.md#1-one-walk-for-each-pair-of-particles).
The exact failure condition is
\[
                      Y>y \quad\text{and}\quad Y'=Y+1.        \tag{1}
\]
If \(Y=y\), rank b sees the correct input on its right.
A predicted left step of Y always occurs. A predicted right
step can be blocked at y. This leaves the actual rank m one
lower than the prediction, in precisely the phase that rounds
back up to the predicted value.

If \(Y=y+1\), the true rank m is on a left cell and has a
forced blocked stay by the even-sector rule. A predicted
left step of Y has X staying at y with a split on the input,
so X is making a free stay. This remains correct with a tie
and the two versions of rank m agree again. A predicted right
step would advance X from y to \(y+1\). The actual tie blocks
it. This proves (1), including consistency of the rounding
at every successful step. On failure the new true ranks b
and m are both at y and rank m now has the required parity.
Thus a fresh forecast after failure needs no rounding.
Neither does the all-one start.

In particular, from the all-one start the first disagreement
through b occurs on the second of **two successive predicted
right steps** when the first is suppressed at m. Until that
event, differences at rank m can occur only on isolated ticks.
The proof of this rule uses the even sector. The width 69
example in the classification is checked separately.

# Counting interacting particles in sliding windows

One can replace the [first contact endpoint count](rank-merge.md)
J by a factor ratio. The letters needed at each scale are just
single rows, with every site that stayed empty over the window
acting as a separator. This relates J to the
[local history method](local-history.md), where retaining all
sites together throughout the lap can be far too expensive.

Use cyclic windows of k consecutive **outputs** of the packed
lap of width \(n\ge2\). Join neighboring particles if their
output gap was zero or one at least once in the window. Take the
maximal components of at least two particles. For each, record
its positions on the last output minus its first position on
that output. Pool the lists from all windows and all components.
Write \(C(k)\) for their distinct count and set
\[
             D_*=\max_{k=1,2,4,8,\ldots} C(k)/k .
\]
Lengths above the smallest power of two at least p can be
omitted, since \(C(k)=p\) for \(k\ge p\).

**Theorem.** For the first packed lap,
\[
 C(k)\le kJ \quad(k\ge1),\qquad
 J\le (n-1)^2\sum_{k=1,2,4,\ldots\le p}\frac{C(4k)}{k}
   \le 8n(n-1)^2 D_* .
\]
Consequently the merge counter takes \(\operatorname{poly}(n)D_*\)
bit work from n alone. The unknown growth of \(D_*\) is equivalent
up to a polynomial to that of J.

## What one row specifies

Throughout the window, each component evolves in isolation.
The first position is fixed, and the normalized row is Catalan.
Indeed, writing \(m_i\) for the greatest observed position of
particle i inside the component, \(m_i\le m_{i-1}+1\) for each
particle after the first by the [maximum argument](mass-kernel-rank.md#two-simultaneous-maxima).
At a contact the inequality holds for the current position.
A position preceding the first contact persists until that contact,
where it either stays or moves by one, with a left move ending at
a tie. Subsequent free ticks preserve the position.

It follows that any one output, with its offset, determines the
entire component history. Pad by zeros in occupancy coordinates
to the number of particles and use ordinary and inverse sweeps.
Equivalently, components are the maximal intervals of sites each
occupied at least once in the window, by the
[activation identity](carry-return-activation.md#the-particle-and-site-ranges).
Discard mass-one intervals. Trailing zeros on the last output need
no encoding, since the entire history recovers the visited sites.

For windows contained in one lap take the first tick in the
window by which all internal cuts of the component have met.
It gives an endpoint counted by J. If the window crosses the
root, it has only one component. The root itself is a J endpoint
by a one-tick witness. In either case one J row and one of k
offsets suffice, proving the first bound.

## Recovering the marked tick

For each distinct J row choose one witness ending at output t
of duration \(k\le d<2k\) with k dyadic. Choose one internal cut
c that made its first contact on t. For each \(0\le r<k\) use
the length-\(4k\) window ending at \(t+r\). It contains the
witness, so a single component contains the chosen range.

For a fixed k and a fixed normalized component row the following
information recovers both the J row and r.

1. Give c within the component. Its **first** contact in the
   last k outputs occurs at t, since those outputs begin no earlier
   than the witness and include t. This fixes r.
2. Give the particle count of the witnessing range. Among all
   intervals ending at t and beginning inside the window, look
   at the component containing c formed by the union of contacts
   in that interval. As the start moves earlier these components
   are nested. The one of the specified size is therefore unique
   when it exists. It occurs at the witness start because both
   exterior cuts were free. Restrict the row at t accordingly.

A component of w particles permits at most \((w-1)^2\) descriptors.
In particular, the k shifts of a given witness cannot collide under
this encoding. This proves the sum bound, and \(p<4^n\) gives the
last inequality. Neither the locations of the original ranges nor
a separate label for each choice of witness start were charged.

### Only large windows need a bound

For \(1\le k\le L\), extending a window on the left preserves
every existing connection. Each old component is a contiguous
factor of a new one at the same final output. Therefore
\(C(k)\le\binom n2 C(L)\). To prove subexponential growth one
may ignore all scales below any subexponential dyadic L, including
L itself in the remaining scales. The price for bounding the
smaller ratios is at most \(\binom n2 L\). More generally one may
thin the dyadic sequence to a subsequence with subexponential
successive ratios, using the next available scale in this argument.

## Direct measurement

The [scanner](rank_window_measure.cpp) keeps the last contact time
at every cut, initially zero because every cut meets at the root.
At output t split wherever the last time is at most \(t-k\).
This handles cyclic windows including those longer than one lap.
A full component always contributes a fresh row. For shorter
components use the internal gap string as the key. With no length
argument the scanner makes one literal pass per dyadic length
through the first power of two at least p.

    g++ -O3 -std=c++17 rank_window_measure.cpp -o /tmp/snaperz-window
    /tmp/snaperz-window 69
    /tmp/snaperz-window 35 2
    python3 -m unittest rank_window_tests

The prefix column counts components starting at the first particle.
Later counts all others. They can share normalized rows. Whole
counts cases covering all n particles and is included in prefix.

| n | k | C(k) | Prefix | Later | Whole |
|---:|---:|---:|---:|---:|---:|
| 35 | 1 | 7284 | 665 | 6712 | 37 |
| 35 | 2 | 26423 | 1143 | 25400 | 43 |
| 35 | 32 | 88236 | 20879 | 67761 | 3550 |
| 35 | 512 | 157644 | 156363 | 1281 | 60739 |
| 69 | 1 | 37293 | 1621 | 35789 | 71 |
| 69 | 4 | 219728 | 5967 | 213946 | 77 |
| 69 | 32 | 461112 | 77048 | 384468 | 139 |
| 69 | 512 | 624906 | 599599 | 25307 | 2261 |
| 69 | 4096 | 650890 | 645221 | 5669 | 16215 |

The largest dyadic ratios at these widths are \(26423/2\) and
\(219728/4\). The [checks](rank_window_tests.py) replay components
from their last rows through width 13, recover the marked tick and
nested range through width 15, and compare the scanner to literal
cyclic windows through width 17.

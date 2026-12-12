# An exceptional wall wait with a reflection certificate

At cut 120 and incoming pile 392 the second positive terminal run
from the [wall construction](wall-kernels.md) ends at phase
**371237020149**. Its last first-visit query takes 371237019715
ordinary sweeps. The balanced row in that query belongs to an
erodible orbit with primitive period **371237020808** and exactly
58 visits to the last site per lap. This orbit is disjoint from
the packed root at width 120.

The original wall has 512 particles on 121 sites. With equal
mass and width, the [first two pulls](wall-opening.md) at cut
120 have different timings. At width 512 the first incoming
pile is only two, and the next pull is at phase 47 from the
all-ones row.

The period calculation below uses only a short approach to the
query and one empty interval ending at a fixed point of contact
reflection. The [checkpoint file](results/wall-wait-120.jsonl)
also permits an independent replay of the entire wait.

## Reproduction

Build the [event counter](event-clock.md) and try the smaller case.

    g++ -O3 -march=native -std=c++17 event_clock.cpp -o /tmp/events
    python3 wall_reflection.py /tmp/events solve 56
    python3 wall_reflection.py /tmp/events record 56 1421607 /tmp/w56.jsonl --block 500000
    python3 wall_reflection.py /tmp/events check /tmp/w56.jsonl --jobs 3
    python3 wall_wait.py /tmp/events check /tmp/w56.jsonl --jobs 3

Use these commands for the long case. The first uses paired layers
and reflection. The second uses general parity layers and replays
the entire wait without a symmetry shortcut. Both cost substantial
CPU time. Adjust the number of workers to suit the machine.

    python3 wall_reflection.py /tmp/events check results/wall-wait-120.jsonl --jobs 4 --paired
    python3 wall_wait.py /tmp/events check results/wall-wait-120.jsonl --jobs 5

To discover the gap without a proposed midpoint, run
`python3 wall_reflection.py /tmp/events solve 120`. To regenerate
the file, use `record 120 185618509851 /tmp/w120.jsonl` with that
same script and executable. Its default block size is 2^33.
[The tests](test_wall_reflection.py) check the archive geometry,
the small constants, erasure times and both replays at width 56.
The long scans are separate from the unit tests.

## The short approach

Let h be at least 24 with h = 8 modulo 16. Write O_r for r
singletons, A for the ordinary sweep and K for
[contact reflection](reflection-bridge.md). K reverses A, preserves
the terminal occupancy and samples particle j of its input at
time h-j, using one-based particle ranks. Define

    Z = (1, h-3, 0^(h-9), 2, 0^6),
    u = h+420,       c = u+13 = h+433,
    y = A^u Z,       x = A^c Z.

**Claim.** K fixes Z. Through time c the only terminal visits from Z are

    h + 30i       for 0 <= i <= 14,
    h + 16 + 30i  for 0 <= i <= 13.

In particular y is the last of 29 visits. The row x is exactly the
exceptional input for pile 392.

To prove this, number sites from zero. At time one the head is
h-2 and the far pair at sites h-7 and h-6 is (1,1). Through time
h-8 the head is h-1-t at time t >= 1, followed by t-1 singletons.
The far pair alternates between (1,1) and (2,0), separated from
the growing prefix by at least one zero. At t=h-8 the pair is
(2,0). The next arriving singleton at h-8 pulls the two, making
a three. For five further ticks an incoming particle passes
through that pile as the tail grows by one singleton per tick.
Thus there is no earlier terminal visit and

    A^(h-2) Z = O_(h-8) || (3,1^5,0,0) = O_(h-8) || A^(-2) O_8.

The same computation proves KZ=Z. At time h-j for 2 <= j <= h-2
the head is j-1 and site one contains one, so rank j is at site
one. The final two ranks both read site h-7 at their respective
times one and zero. Rank one always reads site zero.

During the next 435 sweeps each block of 16 singletons evolves
independently. Its last site is zero after each of those sweeps,
so the gate into the next block acts trivially. The
[sixteen-site calculation](unimodal-return-kernels.md) gives

    S = A^435 O_16 = (2,0,4,0,0,1,1,0,2,0,2,0,2,1,1,0).

The eight-site suffix reaches O_8 at time h. It has period 30
with visits at residues 0 and 16. This gives the claimed times
and shows that

    x = S^((h-8)/16) || A^13 O_8,

where the exponent on S means concatenation. Indeed 433 equals
13 modulo 30. In the wall formula k=8, the cap is 405, the entry
phase is 31 and the offset is 405-392=13. The first eight erasures
of O_h remove its final eight sites by tick 23, without disturbing
the 16-site blocks through tick 435. Hence the same x occurs in
the wall calculation at phase 435. The [implementation](wall_reflection.py)
checks both constructions directly for the requested h.

The source is also erodible. Write G for a sweep followed by
deletion of a terminal singleton and H for the time to empty.
No deletion occurs up to time h-2. From the displayed split, the
eight-site suffix deletes at ticks 2,3,4,5,8,9,10,11 relative
to the split. The earlier blocks have yet to send anything.
Consequently

    H(Z) = h-2 + H(O_(h-8)).

All singleton rows [erode completely](eroding-prefix-invariant.md),
and eventual surviving width is constant along an ordinary orbit.
Direct erasure gives H(Z)=2377 at h=56 and 439891 at h=120.

## Turning a gap into a primitive period

Let j be the first positive terminal time from x, and g=j+13 the
gap between consecutive visits starting at y. The last positive
wall phase is 435+j-1. If

    A^g y = K y      and      g > 2u,

then the primitive period of Z is **p=2u+g**. Indeed

    A^(u+g) Z = K A^u Z = A^(-u) Z.

Every proper divisor of 2u+g is at most (2u+g)/2, strictly below
g. A return of y that early contradicts the empty gap. In one lap,
the interval [-u,u] contains 29 positive-time visits and their
29 reflections, with zero empty. The open remainder (u,u+g)
contains no visit.

The packed root R is K-fixed by the sampling formula applied to
its expanding pile. On the orbit of Z a K-fixed point at time t
requires 2t divisible by p. At both widths below p is even. The
two possible points are Z and the midpoint of the gap. Z differs
from R. The midpoint has to wait g/2 > u > h-1 for its next visit,
while R reaches the terminal in h-1 sweeps. This proves disjointness
without requiring a known period for R.

| h | u | First hit j from x | Gap g from y | Last wall phase | Period of Z |
|---:|---:|---:|---:|---:|---:|
| 56 | 476 | 2843227 | 2843240 | 2843661 | 2844192 |
| 120 | 540 | 371237019715 | 371237019728 | 371237020149 | 371237020808 |

Both tests matter. At h=88 the gap is 10384, exceeding 2u,
but its endpoint differs from Ky. The solver leaves the period
and visit count unset if either test fails.

## What the archive proves

Measure checkpoint times from x. Suppose the first M positive
steps are empty and w=A^M x satisfies Kw=w. Then

    A^(2M-t) x = K A^t x

for every integer t. Times zero through 2M are empty, and after
Kx the next 13 steps end at Ky with a first visit there, by the
short approach. Thus j=2M+13 and g=2M+26. The scan from y in
`solve` examines M+13 steps. A replay from x needs M steps and
the separately checked short approach.

At h=120 the file stores x, 21 endpoints spaced 2^33 apart, then
the fixed row at M=185618509851. The other 23 rows are the 22
reflections in reverse order and the final Ky. The short checker
requires every forward block to be empty through its endpoint,
compares those endpoints, checks the fixed row and the reflected
times and rows, and executes the last 13 sweeps literally. The
full checker instead treats every row as an ordinary checkpoint
and requires the first hit in the last block on its last tick.

These computations reduce the scan length and make verification
parallelizable. The work still grows linearly with the number of
steps examined. Neither an asymptotic gap bound nor a
subexponential packed-root counter follows from this example.

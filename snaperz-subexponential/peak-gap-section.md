# First simultaneous contacts from all ones

Let m,k>=1 and n=m+k. Start at the canonical all-one phase O_n.
The first positive time T(m,k) with **both cuts m-1 and m
balanced** has sharp uniform maximum

    T(48,12) = 1165998.

Every other pair has T<=3784. Equality at 3784 occurs exactly
for k=12 and m=80,112,144,... . Here a cut j is balanced when
the first j cells have total mass j. Equivalently the first m
cells have mass m with last entry one. This is the section of
the [variable exchange](peak-gap-exchange.md), including the
cases where its quick equality test fails.

The [algorithm](peak_gap_section.py) returns T, the number of
physical terminal ones in times 1 through T, and arbitrary cells
of the endpoint. Each operation takes O(log(n+1)) bit work on
binary inputs, with an absolute constant for the initial tables
and bounded literal replays. The result concerns the first return
from one known phase of the root orbit. It does not bound later
return gaps, even on that same orbit.

## Complete clock table

Use the row indexed by m below, reading k from one. Repeat the
final entry of each row for all larger k. Apply the exceptional
entry (48,12) above first.

| m | T in order of increasing k |
| --- | --- |
| 1 modulo 4 | 2 |
| 2 modulo 8 | 5,6 |
| 3 modulo 8 | 6 |
| 4 modulo 8 | 13,14,13,14 |
| 6 modulo 16 | 5,16 |
| 7 modulo 16 | 16 |
| 8 modulo 16 | 31,32,31,34,31,32,31,32 |
| 14 modulo 16 | 5,436 |
| 15 modulo 16 | 436 |
| 16 | 467,468,467,470,467,468,467,468,468,468,467,474,470,468,467,468 |
| 0 modulo 32 | 451,452,451,454,451,452,451,452,452,452,451,458,454,452,451,452 |
| 16 modulo 32, m>=48 | 451,1836,451,1666,451,1836,451,1836,1836,1376,451,3784,1666,1836,451,1836 |

For example, the exceptional width-sixty return has 38 physical
terminal visits and endpoint

    130011170011000015000202110031001500005100001111113302110000.

## A finite proof

Let G sweep and delete one terminal one if present. Let W(j) be
the first **4863** deletion bits of O_j, padded by zeros after
extinction. The following two elementary checks drive the proof.

1. W(64)=W(96), with ones exactly at 436 through 443.
2. W(j) has at most 39 ones at each width j from 64 through 95.

By [deletion-time insertion](deletion-code-counting.md), appending
a singleton to a left word determines the new W from the old W.
Only the supplied horizon is needed. Thus W(j+32)=W(j) for all
j>=64, and the 39-deletion bound holds there too.

For the ordinary trajectory from O_m followed by O_k use

    x_t = G^t O_m || z_t,
    z_0 = O_k,     z_(t+1) = A(1^b || z_t),

where b is the next bit of W(m). Indeed a terminal zero of the
swept left prefix leaves the boundary inert. A terminal one
becomes the first cell seen by the rest of the sweep, proving
the formula also when the left part becomes empty. Let j be
the number of arrivals through a positive time t. With j=0 the
terminal of the m-prefix is zero. Otherwise the simultaneous
contacts occur exactly when the first j cells of z_t have mass j
and end in one. This uses just W(m) and k. Consequently m can be
replaced by

    f(m) = m for m<64, otherwise 64 + (m mod 32)

for this contact test through time 4863.

For 1<=m<=95 and 1<=k<=16, except (48,12), the [certificate](peak_gap_section_test.py)
checks the displayed first returns by ordinary sweeps through at
most 3784 ticks. At k=16 it also verifies that at least m cells
remain under G at the first return. The eroding prefix of O_(m+16)
is therefore still at least m cells long at all earlier times.
By the same concatenation identity, any further right extension
has identical first m cells throughout this interval. This proves
the reduction to min(k,16) at each representative. For m>=64 the
representative is never 48, so the two reductions together stay
within the supplied horizon. Finally (48,12) is checked directly,
including the visit count, endpoint and absence of an earlier
return. This proves the all-width table.

## Terminal counts and random access

The ordinary decomposition with k=1 shows that the terminal
history of O_n through tick 4863 equals that of O_(f(n-1)+1).
In particular ordinary replay at width at most 96 suffices to
sum the visits at every nonexceptional return.

More generally for any site i, zero based, put

    a=f(i),        b=min(64,n-i).

Then for 0<=t<=4863,

    (A^t O_n)[i] = (A^t O_(a+b))[a].                          (1)

First use the decomposition with left length i and the W identity
to replace i by a. The requested site is the cell of the driven
suffix with zero-based index equal to the number of arrivals.
This also works for i=0 with no left word. If the remaining
initial suffix is longer than 64, consider the prefix O_(a+64).
It loses at most 39 cells in the horizon. Its eroding image still
includes site a and shields that cell against any appended suffix.
This proves (1). In particular all sites with i>=64 and n-i>=64
repeat with spatial period 32 in the same time interval.

For reproduction run

    python3 -m unittest peak_gap_section_test

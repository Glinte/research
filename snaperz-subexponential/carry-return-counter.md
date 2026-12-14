# A countdown for circular lifts and finite inverse sweeps

Use the [Fuss sweep](fuss-sweep.md) F of threshold k≥1. Replace
the positions by their multiplicities w at the sites. The same
one-way scan computes both F⁻¹ on the finite interval and the
[lifts](cyclic-fuss.md) on the circle. It uses one integer c≥0.
At each site read w, emit z and change c to d by

    w > 0     d = kw − [c>0]       z = floor(c/k) + [c>0]
    w = 0     d = max(0,c−1)       z = [c>0 and k divides c].

The emitted positions are shifted **right by one** from the
positions of the inverse. The stored mass is floor(c/k), so

    floor(d/k) + z = floor(c/k) + w.                          (1)

For a finite k-Dyck input of m marks start at site zero with c=0.
Read through site k(m−1)+1 inclusive with zero padding, then discard
the first output zero. On a circle with m marks and km sites take
all periodic countdowns. There are zero, one or two. When none
exists use two laps to obtain the doubled lift. An entire lift
uses linear work in the number of sites for either boundary.

## Why this works

Write a for an occupied site of multiplicity r, and g for the
distance to the next occupied site. Put e=[c>0] just before
reading site a. The countdown after it is kr−e. On entering the
next occupied site it has value

    max(0, kr−e−g+1),

so the next bit is f=[g≤kr−e]. By the [run
inversion](fuss-sweep.md#1-inverting-the-scan) the first mark
from a has inverse position a−e. All r marks from a, including
the shift, have positions

    min(a+1−e+kj, a+g+1−f),         0≤j<r.                    (2)

The congruence test at the empty sites emits exactly the terms
strictly between a and a+g. At a itself there is one first mark
if e=1, in addition to the marks from the preceding group.
When f=1, the number from a reaching a+g is

    floor((kr−e−g+1)/k),

which accounts for the quotient in the next emission. When f=0,
even the last mark is strictly before a+g. In the finite case
e=0 at the first occupied site. The last group needs no clipping
because its starting position is at most k times its first rank.
This proves the finite formula, including a single mark.

On the circle the same equations apply with positions unrolled
by adding km each lap. To close the scan, start at a positive
site and try the two bits e. One pass gives the exact returning
countdown, since the first positive input uses only the starting
bit to compute the new state. Take another pass from that returned
value when its positivity agrees with e. A gap other than kr
resets the next bit independently of e. Otherwise every step flips
the bit, giving two or zero solutions according to the parity of
the occupied site count. These are precisely the circular run
inversion choices.

Run `python3 -m unittest -q carry_return_counter_test`. The
[tests](carry_return_counter_test.py) check (1), compare the
[scan](carry_return_counter.py) against both run inversions, and
include rotations and doubled periods. The rule alone gives no
subexponential bound on the number of sweeps.

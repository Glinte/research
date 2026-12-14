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

## A diagonal with one entry per site

For a finite profile y let L=k(m−1). At each site j=0,...,L,
take the row Fʲ y. Let A_j count its marks at positions ≤j.
Use A_(-1)=0. Scan this row from the left with the countdown and
record its value c_j immediately **after** reading site j.

**Proposition.** The stored masses

    M_j = floor(c_j/k) = A_j − A_(j−1)                      (3)

are a bijection on k-Dyck profiles, interpreting M as site
multiplicities. Thus all the omitted residues can be recovered
from the masses. A right-to-left pass on the c vector gives the
new vector for F⁻¹ y.

Indeed the outputs through j are exactly the marks of F^(j−1) y
through j−1, proving (3) by (1). The masses are nonnegative, sum
to m and have A_j≥1+floor(j/k), the k-Dyck inequalities.

To invert, recover in turn the prefix of Fʲ y through j. Begin
with M_0 marks at zero. Suppose the known prefix at j−1 ends at
site r. Apply F to it, giving new last site u. Append M_j marks
at the site

    j     if j−r>k,
    u     otherwise.                                          (4)

The existing marks have their true outputs since the next unknown
input is strictly farther right than the known prefix. For the
additional marks all inputs are ≥j. To finish at most j, each must
either copy its predecessor or stay at j with an incoming gap
greater than k. Only the first can have this latter gap while
staying at j. In case j−r>k the first additional mark cannot
copy, while in the other case it cannot stay at j by the large-gap
rule. This proves (4) even when u=j. At j=L we have all of Fᴸ y,
so L inverse sweeps recover y. This proves injectivity and hence
bijectivity on the finite domain.

For the pass computing d for F⁻¹ y set a=0, then process j from
L down to zero. At each j take the countdown step on state c_j
with input a. Store the new countdown in d_(j+1) if j<L, and
replace a by the emitted mass. Finally put d_0=ka. In fact the
extra site of the scan for Fʲ y is j+1. Its input is exactly the
output at j+2 of the scan for F^(j+1) y. This starts with an empty
site L+1 and ends with the first site of F⁻¹ y, as desired.

## Packed readout

The first mass M_0=m recognizes the packed input exactly. For L>0
the last mass M_L is one precisely when F^(L−1) y has a mark at
L. Thus the diagonal reads the terminal test with one fixed phase
shift, harmless for the visit parity over a lap. At L=0 the mass
is always one. By the [counting theorem](fuss-sweep.md), at k=1
or 2 the ordinary period at width km is k times the number of
passes to return. Width one uses its own zero parity convention.

For k=1 or 2 initialize the packed vector directly as

    (km, k−1, k−1, ..., k−1).

After j forward sweeps of the packed input every position is at
most j, so only M_0 is positive. For k=2 the last position after
j sweeps equals j for 0≤j≤L. Induct on the number of marks. For
one mark this holds immediately. With one extra mark the first
sweep gives the old packed root followed by a mark at one.
After each sweep t=1,...,L+1 that mark lies at t while the old
prefix ends at t−1 by induction. The gap one advances the last
mark again and leaves the prefix evolving independently. This
reaches L+2 as required. Consequently at every j>0 the scan of
Fʲ y emits a positive mass at j. Its new countdown is odd by the
rule, so its value is one.

The [implementation](carry_return_counter.py) includes the section,
its mass-only inverse and the diagonal counter. The
[tests](carry_return_counter_test.py) check these against the
position sweep through five marks for k≤4 and compare packed
counts through width 28 in both modes. Each packed pass takes
O(km) word operations. The running time still depends linearly on
the period.

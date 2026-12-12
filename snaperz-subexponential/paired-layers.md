# One round per row of controlled swaps at even width

For n=2m, start a binary string with m ones and 2m zeros. Sites start
at zero, and missing bits are zero. In row q, starting at **one**,
take all disjoint bonds (i,i+1) with i=m-q mod 2. Exchange the bits
of a bond if at least one of the two bits immediately to its left
is one. Read all bits before the row. Stop on the first row that
leaves the string unchanged, including that row in q. Then

    p_n = 2q,       epsilon_n = [q odd] bit_(3m-3).

A row is an involution even on arbitrary strings. The control is the
OR of the preceding bond, unchanged by swapping it. At a boundary
the extra control sites are fixed. The [counter](paired_layers.py)
takes O(m q) bit operations and O(m) bits of memory. It still pays
for every row. The same row rule describes both full even sectors
after a change of time coordinates.

## Decoding

Use the [alternating rank layers](facilitated-sweep.md) U then V.
U contains every odd-numbered gate H_i. Let the one positions in a
compressed row be s_0<...<s_(m-1) with s_j<=3j, the 2-Dyck condition.
Put u_j=s_j-j and u_m=2m. Given the starting parity L of the active
bonds, define

    C_j = u_(j+1)-u_j,
    a_j = [C_j>0] [s_j differs from L modulo 2],
    b_j = C_j-a_j.

Decode to the alternating-layer gaps (a_0,b_0,...,a_(m-1),b_(m-1)).
Equivalently the two particles in group j occupy u_j and u_j+a_j.
These satisfy all Catalan constraints. Decoding is injective even
when L is unknown, since one can recover all C_j by summing pairs,
and at least one C_j is positive. For the initial string L=m-1 mod 2,
all particles are at zero.

## One row is one round

U changes a_j to [C_j>0][s_j=L mod 2], replacing b_j by C_j-a_j
with the new a_j. Thus U is never idle. In the rest of this proof
a_j and b_j refer to these intermediate gaps. V acts between b_(j-1)
and a_j for 1<=j<m. It changes the first particle of each such
group j but leaves the second in place. Put g=s_j-s_(j-1).

- At a left endpoint s_j=L mod 2, the gap b_(j-1) is zero for
  g=1 or 2 and at least two otherwise. The first particle advances
  precisely for g<=2 and C_j>0. This means an occupied preceding
  bond and a vacant right partner.
- At a right endpoint s_j!=L mod 2, a_j=0. The gap b_(j-1) is one
  exactly for g=2 or 3. Then and only then the first particle moves
  left. This means an occupied preceding bond and a vacant left
  partner.

The cases follow by subtracting a_(j-1) from g-1. The very first
particle is fixed, also in agreement with the swap test. Consequently
the new first positions u'_j equal s'_j-j for the updated string.
The Catalan bounds on these particles give the new 2-Dyck bounds.

For the other particles the target decoding has parity 1-L, so it
requires a'_j=[C'_j>0][s'_j=L mod 2]. An advance consumes a_j=1
and changes the parity as required. A retreat creates gap one with
the correct parity and hence C'_j>=1. On a stationary site the formula
already holds if a_j=1 or if s_j!=L mod 2. In the remaining case
C_j=0 at a left endpoint. Its bond is 11, so C'_j=0 too. This proves
the round conjugacy, including that V is idle exactly on an unchanged
compressed row.

The [idle-layer theorem](facilitated-sweep.md) now gives p_n=2q.
In the row after q rounds the final ordinary particle is at 2m-1
exactly when u_(m-1)=2m-2 and a_(m-1)=1. This requires the last one
at 3m-3 with parity different from the new bond parity m-1+q.
Equivalently q is odd and that bit is set.

## Which ordinary states does this cover?

These are exactly the [two even sectors](defect-front.md). In a
sector state x let h=1-x_0 mod 2 be the starting parity of good
pairs. Let rho be the [retiming](resume-layers.md) for a round U
then V, so rho A = V U rho in function composition order. The
offsets for particles 2j+1 and 2j+2 are **m-j and m-1-j**, respectively,
with the fixed first particle allowed any offset.

It is convenient to characterize the image of V rho first. This
samples **both** particles of group j at time m-1-j. Indeed
V rho = U rho I. The first particle in each group is unchanged by
U, and the second is unchanged by V. This shifted sampling would
conjugate A to U V, with the opposite layer order.

Write y for the ordinary state at time m-1-j. Its good pairs start at
parity h+m-1-j mod 2. Let c be the position of particle 2j+1 in y.
The next group's first position in V rho comes from the preceding
ordinary state I(y), with sentinel 2m for the last group.

At a site c that does not start a good pair, the cumulative number
of particles through c is even. The two particles in group j coincide.
If c starts a good pair, both cells there are odd and positive. The
group splits by one cell exactly when the cumulative number through
c is 2j+1. To read that condition in retimed coordinates, the inverse
sweep increases this cumulative number by one in I(y). The next cell
stays positive during its own inverse gate, so the inverse gate at c
takes one particle from it. Thus the next group
starts strictly above c exactly in the split case, including the
sentinel convention. Since s_j=c+j, the decoding formula holds
with L=h+m mod 2 in both cases.

For surjectivity, each sector has as many states as there are
2-Dyck strings. Replace a good pair (0,2d) by (0,d) or (2c-1,2d+1)
by (c,d). Halve the unpaired even head if present and leave a
trailing singleton zero unchanged. At pair ends the original prefix
bound becomes twice the new mass at least the prefix length. At
a positive first cell of a pair the old cumulative mass is twice
the new one minus one. For an odd prefix length the rounded inequality
is identical. At an even prefix length this case follows from the
preceding prefix bound and the positive increment. Zero first cells
are unchanged in the inequality. The bounds therefore agree in both
directions. The new list gives the numbers of ones before successive
zeros of a 2-Dyck string. Its first cell is positive and its last
cell zero as required. Retiming is injective and so is decoding,
which proves the image assertion for V rho.

Finally V preserves each phase image. U alone changes a lifted
word from phase L to phase 1-L with the same compressed positions.
The full round V U also lands in phase 1-L by the round calculation
above. Since V is involutive, it therefore permutes that phase
image. Applying it once more proves the same image assertion for
the actual round retiming rho.

Run `python -m unittest test_paired_layers` for the complete decoded
round and last-gap test on both phases through m=8, sector equality
through m=5, and comparison with ordinary scalar laps through n=40.

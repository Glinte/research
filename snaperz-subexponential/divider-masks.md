# Digit masks on a family of erodible divider cycles

For r>=0 put h=bit_length(r), including h=0 at zero, and let s
count the ones in the binary expansion of r.

**Theorem.** The [base-four divider](frontier-divider.md) at physical
width 12(r+1) contains at least

    3^(r-h)     distinct erodible cycles, each of period 56 * 4^h
                with exactly 6 * 4^(h-s) terminal visits.

They stay in the alternating even sectors with occupancy at most
six and prefix height at most five. These particular periods are
quadratic in the physical width. The result gives no upper bound
on other divider periods or on the period from the packed root.

[Arithmetic routines](divider_masks.py) recognize, rank and unrank
the associated digit vectors in polynomial work in r. They include
**every constant starting vector**. For a constant vector, given
r, a site and a signed sweep number, a single physical occupancy is
computable in polynomial work in **the binary input lengths**.
So are the period and terminal visits on an arbitrary time interval.

## 1. Synchronous coordinates in any radix

Let q>=2. For the digits z numbered from one, use the update

    z_j <- z_j - [j=1 or z_(j-1)=q-1] mod q,

with all tests on old digits. At q=4 this is one ordinary *forward*
slot of 56 sweeps. Write y_j=q-1-z_j. The rule increments y_j on a
trigger from rank j-1. Let f_j(t)=[y_j(t)=0] be the trigger at
integer slot t and f_0=1.

Define F_j(t) to be one exactly when every set bit k in the
**binary** expansion of j has base-q digit q-1 at position k in
**t**. Count positions from zero. For negative t use remainders
modulo the indicated powers. F_0=1. For j>=1 put k=v_2(j) and

    L_j(t) = digit k of t    if every required higher digit for j matches,
             0               otherwise.

Then L_j(0)=0 and

    L_j(t+1)-L_j(t) = F_(j-1)(t)  mod q.                       (1)

Indeed j-1 has exactly the same higher bits, a missing bit k
and all lower bits present. Only a carry reaching digit k can
change L. If the required higher bits hold, it increases by one
modulo q, even if the carry propagates higher. If they fail, a
change in the higher digits can only occur with the new digit k
equal to zero.

## 2. A complete test for the digit masks

Start S_0=0. At each rank j write k=v_2(j). Choose an offset d_j
in 0,...,q-1 when j is a power of two, or 0,...,q-2 otherwise.
Define

    S_j = S_(j-1) + d_j q^k,
    y_j(t) = 1 + d_j + L_j(t+S_(j-1))  mod q.                 (2)

Then f_j(t)=F_j(t+S_j). When higher required digits match this
tests digit k for q-1-d_j. Adding d_j to this digit puts it at q-1
exactly on that test and without carrying. When they fail the
trigger must vanish because d_j<q-1. The power-of-two case has
no higher requirements. Thus (1) gives the correct synchronous
motion at every rank.

Given any starting vector, solve (2) at t=0 from left to right,
using residues 0,...,q-1. The first disallowed d_j proves that
this rank's trigger cannot be **any** shift of F_j. In fact if
j has b>=2 set bits then the fraction of active times becomes

    1 - (q-1)/q^b > 1/q^b.

This counts all times when the higher requirements fail, together
with those where they hold and digit k is zero. At each earlier
rank the displayed formula still applies. Thus the vectors passing
the test are exactly those with all ranks having the mask
frequencies q^(-popcount(j)).

## 3. Cycle counts and indexing

Write h_j=bit_length(j). The period of F_j is exactly q^h_j.
On that circle, for j positive, a single block of q^(h_j-1)
consecutive times contains all matches. To check a possible
nontrivial period, the subgroup it generates contains equally
spaced points around the circle with spacing at most half the
circumference. A translate of this subgroup cannot fit in that
block, even for q=2. This also proves the period assertion for
composite q. For j=0 the period is one.

Consequently the period of the first r digits in (2) is q^h.
The final trigger occurs q^(h-s) times. At q=4 the physical
realization gives the theorem's sweep period and number of visits.
Different digit cycles give different physical cycles. The seed
prefix fixes time modulo 56, and observing each block at its
respective starting offset recovers the digits, as in the
realization proof.

For any signed shift in slot time, each S_j increases by that
shift modulo q^h_j, by the primitive mask period. At a nonpower
this leaves d_j unchanged. There are (q-1)^(r-h) choices for these
offsets. Each leaves exactly q^h choices for the power-of-two
offsets, which therefore fill a single cycle. Set all the latter
to zero for phase zero. At a general point these same offsets
d_(2^i) are exactly the base-q digits of the phase, by subtracting
the two expressions for S_r. In the program, `rank` returns the
nonpower offsets in base q-1 with the lowest rank least significant,
the phase, and S_r. At q=2 there is just index zero. The procedure
`unrank` computes (2) with the given signed phase.

## 4. Constant inputs

For 0<=b<=q-2 the vector z_j=b is given by the single offset
d=q-2-b at every rank. Write

    W(u) = sum_(1<=i<=u) q^v2(i).

It suffices to show L_j(d W(j-1))=0. In fact for **all** integers
0<=x<=d W(j-1), L_j(x)=0. Let 2^a be the leading bit of j.
For q>2,

    W(2^a-1) = (q^a-2^a)/(q-2).

This follows by counting valuations or induction. For q=2 one has
d=0. If j=2^a then x<q^a, proving the claim. Otherwise let
j=2^a+u. By the valuation pattern,

    d W(j-1) = d W(2^a) + d W(u-1),
    d W(2^a) < (q-1)q^a,      d W(u-1) < q^a.

If digit a of x is not q-1 the test already fails. If it is q-1,
subtract (q-1)q^a to get a remainder at most d W(u-1). The claim
follows by induction on u. Finally z_j=q-1 everywhere is one step
**before** z_j=q-2 everywhere. Thus for b=q-1 use d=0 and phase -1.

For one requested rank, W is available in O(log j) integer operations
by grouping its summands by valuation. This proves random access
to the digits of a constant input trajectory.

## 5. Physical time

Use q=4 from now on. At ordinary sweep time t and block j>=1 the
inverse slot number and offset are quotient and nonnegative remainder

    (v,u) = divmod(-t-34(j-1), 56).

Use digit z_j(-v). The input is F_(j-1)(S_(j-1)-v-1), since the
inverse pass tests its **new** predecessor. The extra phase of the
block is the number of immediately preceding idle inputs modulo
three. This is exactly the distance from S_(j-1)-v to the next
match of F_(j-1), counting a current match as distance zero. Take
the first such integer by increasing the most significant failed
digit to three and minimizing all the lower digits subject to the
mask. For the all-(q-1) state use S_i=-1 throughout. The corresponding
fixed block table gives the physical site. The initial ten sites
use just the seed. At r=0 all twelve use it.

At terminal mark e in 2,4,6,12,14,16 the possible ordinary times are

    56(j+1) - 34r - e,      F_r(S_r+j)=1,

by negating the inverse emission times. This includes r=0. Counting
matches on a half-open interval uses whole periods and a prefix
count by reading the bound in base four from its most significant
digit. At each strict decrease fill the remaining unconstrained
digits arbitrarily and all required digits by threes. All the
single-site and count operations for constant inputs therefore use
polynomial bit work in the lengths of the supplied integers.

Run `python -m unittest test_divider_masks test_frontier_divider`.
The tests include every initial vector through six digits at base
four, other radices, physical sweeps in both directions, interval
counts, large signed jumps and a 512-bit digit count.

## 6. Counting occupancies of any site

For a constant vector, `site_counts` gives all seven counts at a
specified site on a signed half-open interval, still in polynomial
bit work in the **binary** input lengths. Here is the calculation
for a replacement block j. In a whole slot put w=S_(j-1)-v.
The slot's table needs just three values.

* L_j(w) determines the digit by (2).
* F_(j-1)(w-1) is the incoming bit.
* The distance to the next match of F_(j-1) from w, modulo three,
  is the auxiliary phase.

Each has period dividing 4^h_j. Count the joint triples over complete
periods and the remainder of an interval by a constant-size table
per base-four digit. Process a prefix bound from least to most
significant. Retain the comparison with the bound so far, replacing
it whenever unequal digits are seen. For the first value record
digit k=v_2(j) when reached, resetting it to zero on any higher
failed mask requirement. For the second, propagate a subtraction
borrow and test the required digits after subtraction.

For the third retain the residue modulo three of the digits read,
and the wait residue, initially zero. If a digit required by j-1
fails, the least possible matching suffix through that digit has
just zeros and threes, hence residue zero. Reset the wait residue
to minus the current number's residue. Otherwise the wait residue
stays unchanged. In effect only the highest failed requirement
matters. This proves the update since four is one modulo three.

Weight the 56 entries of each selected physical table by its
multiplicity. At either end a partial slot uses one directly
evaluated table. Indeed the times of a whole slot in increasing
ordinary time start at -56v-34(j-1)-55, with offsets 55 down to
zero. For the seed use its periodic table directly. The tests
include 300 short intervals against individual site reads and
a separate terminal count at a width exceeding 2^65.

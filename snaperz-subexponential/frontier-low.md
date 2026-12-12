# Returning to a small third letter in the two-zero branch

In the [two-zero section](frontier-zero.md), the normalized
codes w are exactly the Catalan words with a positive leading
pair. Use length l>=4, giving ordinary width n=l+2. There is a
dichotomy decidable from one section visit.

* A specific high prefix gives a silent core with at least one
  permanent terminal zero, plus independent Catalan words.
  This rules out erodibility, even for the short prefix with
  just **one** high interior letter.
* Every other input reaches a section with third code entry
  0, 1 or 2 in fewer than 8l/3 ordinary sweeps, including a
  strict first return from such a section.

The [algorithm](frontier_low.py) gives the factors in the first
case and the exact code and duration in the second. This concerns
cycles whose maximal leading zero run after the head is two.
The packed root at large width belongs to another branch.

## 1. Complete transition formulas

Use the notation of [the section proof](frontier-zero.md).
The physical word and next normalized code are

    X(w) = (a+2,0,0,I K(h,v)),       w = (a,h,v),
    V(w) = (h,G_2 R(a,v)),           elapsed = a+4,
    G_j = U A^j K,        R(a,v) = U A J^a(0 || K v).

Here A is the ordinary sweep, I its inverse, J increments the
first entry before sweeping, and U=K^(-1) for the tail triangle.
For positive a,h the Catalan equivalence follows from the mass
equation and suffix bounds, which are preserved in both directions
by K and A. In V the new leading pair is positive.

Put v=(b,c,z). In every row below the new first entry is h.
The rest is as follows.

| Condition | Remaining code after the step |
| --- | --- |
| b>=3 | (b-2,R(a+2,(c,z))) |
| b=2 | (c+2,0,G_2 R(a,z)) |
| b=1 | (c+1,R(1,R(a-1,z))) |
| b=0, a=1 | (1,0,G_5(c,z)) |
| b=0, a>=2, c>0 | (c,R(2,R(a-2,z))) |
| b=c=0, a>=2 | (d+2,0,0,G_4 u), where (d,u)=R(a-2,z) |

To see this, expand G_2 R(a,v) as U A³ on the word

    (1+b, J^(a-1)(0 || K(c,z))).

The leading entry permits b pushes before a pull. Each push
is a J on the tail, giving row one if b>=3. For b=2, after
two pushes the tail starts with 1+c followed by
Z=J^a(0 || K z). Pulling gives (2+c,0,A Z), hence row two.

For b=1 the analogous pull occurs after one push, with
Z=J^(a-1)(0 || K z). The final push leaves head 1+c and
tail J(0 || A Z). Applying U gives row three. For b=0,a=1
the word before the three sweeps is (1,0,K(c,z)), giving
row four. Otherwise the first sweep pulls, producing
(2+c,0,A Z) with Z=J^(a-2)(0 || K z). For c positive the two
remaining sweeps push twice, proving row five. At c=0, put
A Z=(d,B). The remaining sweeps push then pull, giving
(2+d,0,0,A² B). Since u=U A B, this gives the last row.

## 2. A static test for the high branch

Choose the maximal run of entries >=3 after the leading pair.
The high branch consists exactly of words of the following
form, with m>=3 and **all** queue letters x_j positive.

    w = (x_0,x_1,2+x_2,...,2+x_(m-1),0,x_m,U Z).

Thus the run must be nonempty and followed by a zero then a
positive entry. Row one, positive passage and the
[collision rule](frontier-rotation.md#2-passing-positive-entries-and-meeting-a-zero)
give a left shift of the x list with x_0 removed. Append b and
replace Z by Z' using

    y = A³ J^(x_0)(0 || Z),          b=y_0,       Z'=A(y[1:]).

Indeed the new code begins with x_1,x_2. The residual call
R(x_0+2,...) passes the intervening positive entries, emits
2+x_m and zero, and leaves G_2 R(x_0,U Z). The appended letter
b is positive, proving invariance. Since V is a permutation,
a cycle outside this class can never enter it.

Set r=2m-5>=1 and e=sum_j(x_j-1). The deficit of Z is exactly
r+e by the code mass, and Z has the suffix bounds. Extract its
last r Catalan words by the
[descending-record decomposition](frontier-islands.md#2-queue-controller-and-separators).

    Z = W || 0 || C_1 || ... || 0 || C_r,        H=|W|.

The core replaces Z by W followed by r zeros, preserving
balance. It always ends in r zeros. Its primitive period is
at most

    2 n binom(m+2H,H).

Indeed W has deficit e, so 0 || W accommodates all x_0
injections while preserving the suffix bounds. All r zeros
remain inert during the scanner transition, and the same
argument applies at every subsequent step. The m+1 positive
letters minus one and the H entries of W sum to H. Each such
state takes x_0+4<=2n sweeps, giving the bound.

For the physical claim use the
[shifted suffix identity](frontier-zero.md#3-a-change-of-mass-preserving-the-tail-and-the-clock).
The auxiliary ordinary head-one code adds two to the first
two entries of w. This preserves the clock and its physical
suffix from index three agrees with the X suffix from index
four at every sweep. This holds for the entire cycle by high
branch invariance. In the auxiliary code all m spacings are
zero. The [pointwise retiming](frontier-islands.md#1-reading-the-physical-state-at-successive-offsets)
and its proof of persistence of the r zeros require only
positivity before the fixed zero and the suffix bounds on W.
They therefore apply directly to this auxiliary word, even
though it has excess mass. In particular at time m+2 the
suffix of X starting at m+4 is Z.

The insertion rule now follows exactly as for
[the color-one factors](frontier-islands.md#3-why-the-factors-remain-independent).
Insert I^(m+2) C_j after core zero j. The factors advance
by ordinary sweeps. To verify the code after insertion, note
that the first m+4 entries agree with those of the core at all
times. In particular at each two-zero section the initial head
gives a, the entry at index three one tick later gives h, and
the entry at index four two ticks later gives the third code
letter. Thus the inserted word also satisfies the high third
letter test at every section, justifying the shifted suffix
identity on all intervals. The auxiliary retiming now reads off
the same entries through x_m as for the core, and the suffix at
time m+2 recovers Z. This verifies the entire initial code.
Consequently periods combine by least common multiple,
and the terminal count is supplied by the last factor. The cut
before the first permanent zero has strictly positive surplus r
throughout. The [contact criterion](periodic-contact-transfer.md)
therefore excludes erodibility.

## 3. First return outside the high branch

When the third entry is already at most two, perform one step
by the table first and charge its cost, at most l+3. Stop when
the new third entry is small. If a high run of length s>=1
is present, write the current word

    (x_0,x_1,2+x_2,...,2+x_(s+1),tail).

The first entry of tail is less than three. The mass forces a
nonempty tail and rules out a single terminal zero following
the run. By exclusion of the high branch, tail begins with
1, 2 or two zeros.

For j=0,...,s-1, in order, do the following to tail.

* At (c,z) with c=1 or 2, replace it by (c,R(x_j+2,z)).
* At (0,0,z), replace it by (2,0,G_2 R(x_j,z)).

The second case can occur only for j=0. Each step is row one
followed by positive passage up to tail, with a collision in
the second case. Thus exactly s steps lead to the next small
letter, with no earlier one. The new code is (x_s,x_(s+1),tail)
and the additional ordinary duration is

    sum_(j=0..s-1) x_j + 4s.

Since x_s and x_(s+1) are positive, this is at most l+2s-2.
We have 3s+2<=l by the mass of the initial run. Adding the
optional first step gives at most (8l-1)/3 as claimed.

The [tests](test_frontier_low.py) verify the table and return
clocks on all eligible codes through length nine, check the
high branch, phase shifts and factor steps through length ten,
and test longer runs with each possible low ending. Run
`python -m unittest test_frontier_low`.

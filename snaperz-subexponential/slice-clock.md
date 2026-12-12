# An exact decomposition of terminal return clocks

In [last-prime coordinates](prime-slices.md) one can erase the right
word in at most its width in forward sweeps. The complete erasure
record is bijective and has an elementary ballot constraint. This
contrasts with erasure of the left word, which can get stuck forever.
The two different erasures give exact accounting for every exceptional
terminal gap and a forward test for all minimum gaps.

## 1. Two clocks

Write x=u||P(v), with m=|u| and b=|v|. A descent means that m decreases
by one. This occurs when A(u) ends in one. Each tick of the right word
uses only the descent bit as input.

* On a descent use v'=A((1)||v), releasing nothing.
* Otherwise take the length r of the initial run of ones of v. Release
  r singletons to the left and set v'=A(v[r:]). Call r>0 a rise.

The empty word stays empty on a nondescending tick. Put h=v_0 and
g equal to the initial run length of **positive** entries of v, with
h=g=0 on the empty word. Define

    T(v) = b+1-g    for b>0,     T(empty)=0.

A descent increases h by one, resets g to one and sets T(v')=b+1.
On any nondescending tick with b>0,

    T(v') = T(v)-1,
    h' = h-1             when r=0.

Indeed r=0 means the head pushes. After removing any leading ones,
a nonempty remnant has head at least two. The initial push travels
through all its positive entries, filling the first zero. Either this
zero is last or the next gate clears the following cell. Hence g'
equals g-r+1. If all b entries are released, T falls from one to zero.
This proves the formulas. In particular T is the exact time to empty
under uninterrupted nondescending ticks. After a descent the time is
maximal for the new size.

## 2. A short complete code

List the release times (t_1,...,t_b), with repetitions for simultaneous
releases, when starting from v with no descents. For b>0 the possible
records are precisely

    1 <= t_1 <= ... <= t_b = T <= b,
    t_i > T-b+i          for i<b.                          (1)

These inequalities and bijectivity follow from a second realization.
Use the [particle reflection](family-reversal.md) y=D(v), with

    D A = I D,     D((1)||w) = A((1)||D(w)),     I=A^(-1).

The second identity follows from the creation recursion for D, including
the empty suffix. The head of y is g. In these coordinates a descent
just prepends one. To execute a nondescending tick, apply I and, if its
head is one, delete it and release one singleton. Repeat until I gives
a head greater than one or the word empties. Indeed when v=(1)||w,
I D(v)=(1)||D(w). For a nonempty v with h>1, I D(v)=D(A v)
has head g+1. This proves equivalence even with multiple releases.

Each inverse application now makes a walk of the head starting at g
and ending at zero. A release decreases the head by one and the width
by one. Without release the head increases by one. This follows
directly from the inverse gate at a positive head. The potential
twice the width minus the head decreases by one in both cases.
Thus there are b downsteps and b-g upsteps. Conversely **every** such
walk positive until its last step is valid, and it decodes uniquely.
Starting at the empty word, undo a downstep by y -> A((1)||y) and an
upstep by y -> A(y). For the latter the current head is at least two,
by strict positivity of the original walk.

Release i occurs after exactly t_i-1 upsteps. Thus the head just
after that release is g+t_i-1-i=b-T+t_i-i. Requiring positivity for
i<b gives precisely (1). The prescribed upstep counts determine the
walk uniquely. A decoder in the original coordinates also works. At
times T down to one apply I to the current word and prepend one
singleton for each release at that time. The forward and inverse
constructions take O(b^2) coordinate operations. The up/down walk with
its starting height needs O(b) bits.

## 3. Every nontrivial terminal gap

Consider a complete interval between successive visits to terminal
one, starting at u||(1), so v is initially empty. If the first tick
does not descend, the gap q is one. Otherwise, let d be the total
number of descents and let c_j be the new head h' after each rise
that **does not** empty the right word. Then

    q = 2d + sum_j c_j.                                   (2)

The final rise empties the right word, and all other nondescending
ticks start with nonempty v. A descent increases h by one. Every
other tick subtracts one from h, with the additional term c_j when
a rise starting at h=1 leaves a nonempty word. The total change in h
is zero. This proves (2). Also, if the final descent is at time s and
leaves right width b, then q=s+b.

If the endpoint ends in a maximal run of L ones, the final rise has
size L-1. Immediately before attaching the singletons the swept left
word is empty or ends in zero. The sum of the sizes of all rises is d.
Consequently

    q - (2L-2) = sum_(nonfinal rises j) (2r_j + c_j).       (3)

This strengthens the [minimum-clock formula](scalar-fibre-polynomial.md).
Any exception costs at least three additional ticks. In either
[even sector](defect-front.md) every c_j is positive and even, so every
exception there costs at least four. To see the parity, a partial rise
has v=(1)^r||w with w_0>=2. In the physical input the cell w_0 is
preceded by a positive cell of P(v). It cannot be an even positive
cell, which in a good pair must follow zero. Hence c_j=w_0-1 is even.
The final L in that sector is even too, since the trailing ones following
a zero or the left endpoint must be paired.

## 4. A test from the source

For q>1 equality in (3) means a single rise, with d=L-1.
Immediately after the final descent the right width is then d and
its drain time is d. Thus s=q-d=d, forcing **all d descents first**.
Conversely d consecutive descents from an empty right word give
the root (d,0,...,0). With no further descents it releases all d
singletons at once on the d-th following tick.

Accordingly start the ordinary left eroder G on u. Count its initial
consecutive deletions k. If k=0 the endpoint prefix is A(u), q=1.
Otherwise a minimum gap occurs exactly when the next k ticks contain
no deletion. In that case the endpoint prefix is G^(2k)(u)||(1)^k
and q=2k. This is a polynomial test from the source, without knowing
the endpoint run L or an inverse trajectory. It works even when the
left eroder never empties.

For a cyclic binary drive on the right, the same head balance implies
that at most half the ticks descend. At equality there are no idle
empty ticks and no partial rises. There must be a rise, by finite
width. Cutting the cycle immediately after one, the entire drive
is therefore a concatenation of blocks 1^k 0^k with k>=1, each
starting with an empty right word. Conversely any such concatenation
closes the right dynamics. Realizing it from an actual left trajectory
is a separate requirement.

## 5. Checks and remaining work

Run `python -m unittest test_slice_clock` and
`python slice_clock.py 16 24 31 35 40 50 69`.
The [code](slice_clock.py) checks (1) including all weakly increasing
candidate lists through b=9. It checks the dual updates against
the physical split through n=9, the source test and (2) against
literal returns through n=10, and parity on both sectors through n=12.

| n | p_n | Gaps | Exceptions | Largest q | Descents in it |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 466 | 2 | 1 | 436 | 155 |
| 24 | 942 | 58 | 29 | 56 | 21 |
| 31 | 115318 | 45826 | 251 | 9983 | 2687 |
| 35 | 201661 | 56320 | 93 | 86239 | 23614 |
| 40 | 21606 | 608 | 119 | 12492 | 3752 |
| 50 | 439822 | 71672 | 3 | 293552 | 76343 |
| 69 | 1125011 | 791548 | 0 | 136 | 68 |

In the largest width-50 gap there are 42,275 partial rises. The counts
of corrections 2,4,...,16 are 24,244, 11,064, 4,705, 1,652, 401, 152,
35 and 22. They contribute 140,866 ticks in (2), and twice the descent
count contributes the other 152,686. The final rise has size five.
The audit takes one split step per tick. The formulas identify exactly
which quantities must be aggregated, with no fast constructor yet for
their distribution or the left trajectory.

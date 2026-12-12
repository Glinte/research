# The exact support horizon and its unique long ambiguity

Let H(n) be the least **positive** number of consecutive zero/nonzero
masks which determine a width-n Catalan state, either forward or
backward in time. Then

    H(1),...,H(5) = 1,1,2,3,5,
    H(n) = 2n-6                                    for n >= 6.

For every n>=7 there is exactly **one unordered pair** sharing
H(n)-1 consecutive inverse masks. The two states occur three
ticks apart on the [cap-four wave](bounded-four-waves.md) of primitive
period 3n-8. Its phases in the earlier formula are -2 and 1. Thus
2n-7 frames suffice if the input is known to be erodible, or
if it is known to lie on the packed orbit. The same holds even
when comparing one such input to an arbitrary Catalan state.
This improves the [linear separation bound](support-history.md),
without making orbit traversal subexponential.

## 1. Characteristics

Use inverse time t and sites numbered from zero. At a positive
site j, a difference between two rows with the same mask stays
at j if the right neighbor is positive and moves to j+1 otherwise.
This is the [support characteristic](support-history.md). A
difference reaching a site where one value is zero ends the mask
agreement. Surviving differences preserve order and magnitude.
Write r for the rightmost difference and M for the mass through
r, equal in both rows. As long as the masks agree,

    r(t)+M(t) = r(0)+M(0)+t <= 2n-2.                         (1)

Indeed a stay increases M by one, and a move preserves M.
The last site cannot differ. Also r(0)>=1, and M(0)>=r(0)+2
since the larger of the differing positive values is at least
two and the earlier prefix satisfies the Catalan inequality.

On matching masks the coordinatewise minimum w of the two states
itself follows the inverse sweep I. Each output is a constant
or a single old coordinate plus a mask-dependent offset. At an
interior positive site with positive right neighbor its update is

    w'_j = w_j + 1 - [w_(j-1)>0].

With zero right neighbor the new value there is 1-[w_(j-1)>0]
and the formerly empty next cell gets w_j-1. Use a zero to the
left of the head. These rules follow from the inverse flux formula.

One useful exclusion is r=1 with the smaller value one and a
positive head. The difference cannot move since moving would
expose the one. While it stays, the smaller value remains one.
The same reasoning applies to r=2 if the preceding site is positive.
That site stays positive with constant value while r stays there.
In either case (1) with r fixed bounds t by n-M(0).

## 2. Two adjacent differences

Suppose r(0)=1 and the smaller right value is two. There are just
two differences. Between the left difference l (excluded) and r
(included) the word of w is initially (2). Until agreement ends
there are just two possible words.

* (2) stays (2) if r stays. A right move changes it to (0,1).
  In both cases l stays.
* (0,1) forces r to stay, or the one would be exposed. The left
  difference must move and the new word is (2).

In particular k>=1 right moves require at least 2k-1 ticks.
Suppose also w_0=1 initially. If the very first tick moves r,
there cannot be three right moves during agreement. On the first
tick w_0 grows to two and on the next tick l moves to site one
with smaller value one. It now has a positive neighbor on its
left forever. Its smaller value cannot increase while staying
and its next move would end agreement. A third right move
requires that left move.

For n>=6, agreement through t=2n-7 would require r(0)+M(0)<=5
in (1). Thus r(0)=1 and M(0)<=4. The exclusion of a smaller one
leaves only the initial pairs 13 and 22 with a common suffix.
Reaching r>=n-2 would require n-3 right moves in exactly 2(n-3)-1
ticks. This requires a move on the first tick, contradicting
the preceding paragraph. This proves the claimed upper bound.

## 3. Uniqueness one frame earlier

Now let n>=7 and suppose the masks agree through t=2n-8. We must
also check the case r(0)+M(0)=6. This would require r(t)=n-2,
M(t)=n. The two values there are necessarily one and two, so
the initial rightmost difference has magnitude one.

If r(0)=2 then M(0)=4, and the larger third cell is two with
two initial ones. The exclusion in section 1 applies. Otherwise
r(0)=1 and M(0)=5. A smaller two cannot make n-3 right moves in
the available time. The only other case needing analysis is
a smaller three, with the two initial pairs 14 and 23.

Here the words strictly after l through r have these transitions.

| Current word | r stays | r moves |
|---|---|---|
| (3) | (3) | (0,2) |
| (0,2) | (3) | (1,1) |
| (1,1) | (1,1) | impossible |

This is the same inverse rule, including the forced left move at
(0,2). Only the final two right moves can be consecutive.
Consequently n-3 moves take at least 2(n-3)-2 ticks. Equality
forces the first move on the first tick. Again w_0=1 then traps
the left difference at site one after the second tick. Even
allowing the extra final move, this cannot achieve n-3>=4 moves.

It remains to consider 13 and 22. We need at least n-4 right
moves. The first tick must be a stay by section 2. There is
just enough time to make those moves on ticks 2,4,...,2n-8.
The final r=n-3 has M=n, so the suffix after r is two zeros.

The entire initial suffix is forced. Consider any pair of ticks
2a+1, 2a+2 over which r first stays then moves. At the start
write U for the part of w after r. During the first tick the
incoming inverse flux there is -1. On the second it is +1,
since the smaller right value is now two next to a zero.
At the end the old suffix positions hold (1,V), where V is the
suffix after the new r. Therefore with A the forward sweep,

    (1,V) = I(I(U)-e_0)+e_0,       U = A(A((0,V))+e_0).

This recovers every U going back from the two final zeros.
Hence there is at most one pair.

## 4. A single extra unit and the complete orbit

Use the following three-phase background b_t of mass n-1 at n>=6.

* Its first two values are 12, 22, 30 respectively at times
  0,1,2 modulo three.
* At 2<=j<=n-4 its value is (j+t) modulo three.
* At j=n-3 take the positivity bit of (j+t) modulo three.
  Finish with two zeros.

The inverse rules above give I b_t=b_(t+1). For example in the
interior a zero following a two becomes a one, a one followed
by two becomes two, and a two followed by zero becomes zero.
The truncated final bit cycles through zero, one, one in the
corresponding phases. The three head pairs obey the same update
with the zero left neighbor. At time zero every prefix through
site n-2 has at least its length in mass, by grouping the
repeated 201 triples with the initial 12. Thus adding one unit
at site one or zero gives two Catalan states x and y.

The additional unit at a positive site follows the difference
rule against b_t. From y it reaches x in three ticks. From x
its position is 1+floor(t/2) for 0<=t<=2n-8. Indeed it stays
at site one on the first tick, then alternates moving and
staying. At site j>=2 on arrival the background value is one
and the right neighbor is positive until j=n-3. It next moves
onto the empty site n-2 at t=2n-7. Thus x and y have exactly
2n-7 common frames. The small widths n<=5 are checked by
the exhaustive test below.

Here is the remaining trajectory of x. Put p=3n-8. At times

    2n-6 <= t <= p-3,        j=p-1-t,

use b_t strictly before j and b_(t-1) from j on. At the initial
such time j=n-3. Directly after the extra unit reached n-2,
the inverse rule empties that site and leaves one at n-3,
which is exactly this splice. While j>=3, t+j is divisible by
three. The left neighbor j-1 has value two, followed by a
positive value at j in the spliced row instead of a zero.
Thus the output at j-1 is two, as required by the old left
phase. From j onward the inverse update agrees with that of
b_(t-1) because site j-1 was positive in both phases. All
earlier outputs are those of b_t. The splice therefore moves
left by one. At j=2 the result is y itself. The final three
ticks return to x. The visit to site n-2 is unique and the
last site never activates, proving primitivity and silence.

The [random-access formula](support_wave.py) gives any coordinate
at signed inverse time t in polynomial bit work in the binary
width and time. Run `python3 -m unittest test_support_wave`.
The tests check the separation and uniqueness through width ten,
every phase of the wave through width 64, and the extremal pairs
through width 100.

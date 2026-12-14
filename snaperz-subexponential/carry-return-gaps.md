# Discharges and moving gaps

The [counter](carry_return_gaps.py) erases all ticks at empty sites
and all adjacent 11 ticks from each site history. A second family
of words follows the motion across each gap of empty sites.
Here is a sufficient condition for counting the packed period.

Use inverse ticks starting with the packed root and ending just
before the first return. Sites are 0 through n−1. For a fixed site i,
write L,S,U for the support bits left of, at and right of i. Missing
sites are empty. A **discharge** means SU=10. Define two families of
words, each in its own chronological order.

* At each site i, record just the discharges. Each letter of D_i is
  (x,L,k,c,g), where x is the pile size, k is the next occupied site
  strictly to the right, or n+1 if absent, g is the length of the
  immediately preceding 11 run, and c counts its ticks with L=0.
  Use only the observed past for the initial discharge.
* At each k=2,...,n−1 and k=n+1 record discharges with that k,
  regardless of their site. Each letter of C_k is +1 if x>1 and
  −L otherwise.

Let Z be at least one and at least the number of distinct length-r
substrings divided by r for each separate word and every r>0.
**The period, terminal parity and pulse count are computable from
n alone in poly(n,Z) bit work.** This includes finding the words.
A uniform subexponential grammar bound for each of the separate
words would therefore suffice. No such bound is known.

## Reading the gaps

By the [inverse rule](local-history.md), an empty site receives
the positive part of the left pile minus one. For x positive the
new value is 1−L+x U. During a run of 11 at i, once L becomes one
it stays one, and that run ends in a discharge. Each tick shortens
the initial string of occupied sites starting at i by one until
just site i remains. Thus

    0 <= c <= g <= n−1−i,     L=0 implies c=g.

A discharge together with those g earlier ticks is a piece of a
positive interval. The pile starts at v=x−c>0, gains one on each
of the first c ticks, then stays constant up to the discharge.
Call a discharge A for x=1 and B for x>1. A B wakes the site on
the right, an A leaves it empty. Either leaves the site itself at
1−L. As long as a site is empty, the support of its right neighbor
is frozen.

Call k the color of a discharge. A finite color k occurs exactly
when k is occupied and k−1 is empty. Then the discharging site is
the last occupied site q before k. While k−1 is empty, k remains
occupied. The frontier q moves by the step recorded on C_k.

* After B the site q+1 is occupied.
* After A with L=1 the site q−1 remains occupied and q empties.
* After A with L=0 the same q stays occupied.

A finite color is born only just after B at k−1 with L=1, with
q=k−2. Its lifetime ends with a +1 step at k−2. No finite color
is present initially. Read C_k as a walk on 0,...,k−2 starting
at the top and resetting there after each such exit. Color n+1
is permanent, with a walk starting at 0 and staying in 0,...,n−1.
Its frontier is the rightmost occupied site. There is one step
of this walk per tick.

## Testing proposed prefixes

An auxiliary word P_i gives L on all SU=11 ticks, needed when the
test ends partway through a piece. On the true lap this is just
D_i with each letter replaced by

    0^c 1^(g−c),

followed by at most n extra bits. Hence P_i has a grammar of size
polynomial in n and Z by the [history construction](local-history.md).

Given proposed words and a horizon H, check for the true prefixes
on H ticks, with no second packed input. At H=0 use the root.
Otherwise read H letters of the permanent color. Label each by its
departing site and check the walk. Proceed downwards in i.

1. For each k at least i+2, project C_k to the steps departing
   from i. The sum of the lengths fixes how much D_i to read.
   Compare the projections with the steps obtained by filtering
   D_i by color. Check all field bounds, including x=1 at the last
   site. The first discharge, if any, has permanent color and g=0.
   The next discharge after A must have its same color and g=0.
   After B the next g is positive.
2. The number of 11 ticks here is already known, initially zero
   at the last site. Read that much P_i and check its required
   expansion above. The remainder must be a trailing run
   0^a 1^(h−a) with h at most n−1−i, possible only after B if h>0.
   This gives the pending gains a and span h at the endpoint.
3. Together D_i and P_i now account for all positive ticks, at
   most H. The number with L=1 is the 11 count for site i−1.
   The number with L=0 gives the length to read on C_i for i>=2.
   Tag and check that walk. For i=1 the latter number must be
   zero. At i=0 all H ticks have S=1,L=0.

Recover the endpoint by total flux. With f_(−1)=n use

    f_i = sum_(D_i) (x−1) − length(P_i),
    end_i = f_(i−1) − f_i.

Require a nonnegative Catalan endpoint and the correct final
frontier for each color present there. At the head the first
discharge must have x=n, and no other one may have x=n.

### Grouping positive intervals

In each D_i end an interval after each L=1. Each piece after the
first in an interval must start at one. If the endpoint is positive,
append a final piece starting at end_i−a>0 with h ticks and no
discharge. This includes activation exactly at the horizon, with
zero ticks observed. If the endpoint is empty require h=0 and no
open interval. The head has one interval starting at n.

For each interval make a record (v,r,s,z). The first pile size is v.
The left support during the interval is 0^r 1^s. Sum the contributions

    (c+1−L, g−c+L) per discharge,
    (a, h−a)        for the final unfinished piece.

The color z for the gap after the interval is the closing discharge's
color for A, i+1 for B, and zero as a placeholder for an open interval.

At adjacent sites X and Y=X+1 compare the B discharges at X with
the positive intervals at Y, one for one in order.

* Require x−1=v. The L bit of this B at X must equal [r>0].
  When r=s=0 use [end_X=0] instead.
* Require s to equal the next g at X or the final pending span
  there if no later discharge is seen.
* Require the B's color to equal the preceding Y interval's z,
  using permanent color before the first. If X ends with A, its
  color must equal the last Y interval's z or the permanent color
  if no interval was seen.

Finally compare the positive r values with the lengths of successive
lifetimes in C_Y. Count only observed ticks. The lifetime must end
in a top exit exactly when s>0 or end_X>0. For Y=1 use no lifetimes.
All comparisons use ordered projections with no sorting by time.

## Why these tests force the actual timing

The tests specify candidate histories even at sites where the
empty runs could be very long. To see the implicit timing, insert
the following empty ticks into each site's positive pieces.

* Before the first discharge count the steps of the permanent walk
  before its first visit to this site, or H if it never visits.
* A discharge with L=0 needs no empty ticks.
* After B at i with L=1 insert the corresponding lifetime of
  C_(i+1). This is the r from the matched interval to the right,
  possibly zero at the horizon.
* After A at i with L=1 and color k count the steps strictly after
  that step of C_k up to but excluding its next visit to i, or
  through the end of C_k if there is no such visit. These are the
  steps of a downward excursion. It cannot reach a top exit
  without first revisiting i.

Only the proof uses these insertions. Each visit to i in a
particular walk has an unambiguous ordinal in D_i by the projection
test. We show by induction from the head that the histories agree
in time, including incomplete intervals at H.

The head has all H ticks. Assume X has its timeline. Each B at X
starts a Y-positive interval on the next tick. First X is empty
for r ticks by the insertion rule and the lifetime test, then
positive in 11 for s ticks by the next-span test. This gives
exactly the Y pieces and left supports in each positive interval.
The intervening Y-empty blocks at X consist of a string of A
discharges followed by a B, possibly truncated at H, including
the empty ticks after their A discharges. The first such block
also includes the initial zeros of X. The colors within each
block must be constant by the A successor test, with that color
fixed by the preceding Y interval or the initial condition.

For the first block, the permanent walk up to its first arrival
at Y counts exactly those ticks. It first reaches X, then stays
at X or makes downward excursions there until the step up to Y.
For later blocks there are two cases.

* After Y closes with B, the block at X has color Y+1. Here X is
  the top of the walk. The block is one lifetime, including all
  excursions down from X and ending with the exit to Y when
  completed.
* After Y closes with A of color k, the walk of color k steps
  down from Y to X. The X block counts its excursion below Y
  until the next arrival at Y. Each stay or downward excursion
  at X has exactly the duration used by the insertion rule there.

These identifications preserve order even when colors recur.
For a fixed k>Y+1 each descent from Y starts just one such block
at X. The initial permanent block comes first for that color.
The projection to X cuts precisely at each B, since that is the
only upward step. For k=Y+1 those cuts are the lifetime boundaries.
A last descent or birth exactly at H needs no observed step.
Thus the lengths are exactly the empty durations inserted at Y,
including a possible final truncation. This proves the induction.

Now the first pile of each interval and every subsequent gain,
plateau and reset obey the inverse equation. Empty sites wake
exactly on the matched B transfers. The colors also agree with
the resulting row history. While Y is empty, the first occupied
site after Y stays fixed, or remains absent. At the start of
that empty block it is Y+1 after a closing B and inherited from
Y after a closing A, with permanent color initially. This verifies
the labels from right to left. Thus there are no spurious prefixes.
Conversely all tests follow from the inverse equations, including
the initial and final conventions. Since a packed input is exactly
a head discharge with x=n, the no-return check is exact.

## Cost and construction

Walk tagging uses a bounded-state scan. To group intervals on a
binary grammar, store the first and last partial interval records
and a grammar of the intervening complete records. Join across one
seam by addition and check the new piece's starting size. Lifetime
lengths use the same operation. Integers have polynomial bit size
since the lap has fewer than 4^n ticks. All other tests are local
maps, counts, slices and [exact compressed equality](local_history_words.py).

Use independent [online predictors](local-history.md) on D, P and C.
Every tick emits at least its permanent step. Binary search the
maximum common accepted horizon, bounded by the permanent offer.
Acceptance means exactly that every emitted letter up to that
horizon agrees with its own offer and the input rows have no
second root. Thus a nonterminal extension exhausts an offer or
can be followed by one literal tick correcting a failed offer.
The predictor bounds give polynomial work in n and Z. The pending
gains and spans at the endpoint allow the next literal step.
Count the terminal site's discharges modulo two for epsilon when
n>1 and set epsilon=0 at n=1.

    from carry_return_gaps import Discharges
    print(Discharges().packed(15))

The [tests](test_carry_return_gaps.py) check the frontier rule on
all Catalan rows through width eight, individual prefix edits,
multiple laps with a compressed horizon greater than 2^40 and
construction from n alone.

## Smaller words by thresholding the gaps

The [threshold counter](carry_return_masks.py) weakens the
hypothesis. Retain the C walks. In place of D use these separate
histories. Write b=1 for B, b=0 for A and let m be the step
determined by (L,b). Denote the actual color by j.

| Word | When to record | Letter |
| --- | --- | --- |
| A_i | Each discharge | L,b |
| Q_(i,k) | Discharge with j at least k | m, [j=k] |
| F_i | Each discharge | L,c |
| K_i | Each discharge with g>0 | L,g |
| B_i | Each discharge with L=1 | g |

For Q take k=i+2,...,n−1 and then n+1, in that order. A_i and B_i
are word names, while A and B without subscripts name discharge
types. F,K,B are exactly the [edge clocks](idle-history.md).
The same polynomial bound holds with Z computed on these words
and C. Each replacement for D is just a filtered projection of
D, so the first criterion implies this one.

### Checking the actions and clocks

At i, once the walks above it are available, the number of
discharges is fixed. Read that much A and F. The attached
positive gap bit [g>0] at each discharge is the preceding b,
initially zero. The fresh bit, saying that this piece begins
a positive interval by activation from empty, is the preceding L,
initially one except at the head. This supplies all flags
needed for the two directions of the
[edge clock test](idle-history.md#checking-the-lists).

Concretely, the clock test checks two auxiliary lists of pairs
(c,g) where L=1 and (c,x−1) where fresh. The outgoing mass list
(fresh,x−1) on discharges with b=1 is also predicted separately.
Their grammars are controlled by F,K,B on the true lap by the
[reflected transfers](idle-history.md#reflection-supplies-the-transfer-amounts)
and [addition theorem](additive-history.md). For checking arbitrary
offers, compare flags, positive bits, c and positive amounts
on the filtered projections in the clock test. This fixes every
discharge's numerical data without producing the joint D word.

For partial prefixes replace P by a shorter auxiliary word.
Emit 0 at each 011 gain and 1 at the first positive tick with L=1
of each interval. Completed pieces contribute

    0^c 1^L,

a direct expansion of F. The number h of unfinished 11 ticks
is the previous edge's known 11 count here minus the sum of K
amounts. Consume zeros up to h or stop after the first one,
whichever comes first. The number a of zeros consumed is exactly
the number of pending gains. No later bit is needed in this run.
This word has a grammar controlled by F and n, including the
unfinished part of the lap.

The left-empty count for C_i is now the sum of c+1−L over F
plus a. The flux and endpoint checks are unchanged. No joint
interval summaries are necessary.

* The r counts of the positive intervals use only F, grouped
  at L=1 with the contribution a for the pending piece.
  All completed intervals have s>0. For an open last interval
  use s=h−a. This checks the L test on transfers and the lifetime
  list of C_i.
* Each completed interval has s=g+1−c from its final discharge
  alone. Use the first auxiliary list above, appending h−a for
  any last open interval. Compare with K amounts to the left,
  appending its pending span if it ends in B.
* The activation sizes use x−c from the second auxiliary list.
  For an open interval with no discharge yet, append the endpoint
  size minus a. Compare with outgoing positive masses to the left.

### Checking colors one threshold at a time

At the first threshold compare the movements to those from A_i.
At every threshold compare the marked steps with visits to i
on C_k. The unmarked movement word fixes the length and movements
of the next Q, and must be empty after the permanent threshold.
Thus each discharge has a unique implicit color at which it was
removed. The first marked bit on its path determines this color.

Consider adjacent sites X=i and Y=i+1. If Y ends empty, append
a virtual B at X of the color given by the first occupied site
strictly after Y at the endpoint, or permanent if absent.
Append it only to the Q words whose thresholds it reaches.
This finishes the last empty block, even if it has no observed
X discharge. If Y ends occupied require X to have ended in B.

Within each Q require the bit after a non-upward movement to
agree with that movement's bit whenever a successor is present.
This forces colors to stay constant after every A. Indeed at
the first threshold the two events are consecutive. If both
survive, they are consecutive at the next threshold too.

Compare the bits on upward movements in Q_(X,k), including the
virtual B when appropriate, with these two lists.

* For finite k=Y+1 use b at the closing discharges L=1 of Y.
* For every k>Y+1 use the bits on downward movements of Q_(Y,k).

In each case prepend [k=n+1] for the initial gap. The first list
says exactly which blocks have nearest possible color, since
that happens after a closing B. All other blocks follow a closing
A, hence a downward step at Y, or start the lap. For these blocks
the next threshold checks the next possible color. Removing its
marked events on both sides leaves the next comparison, and so
on through permanent color. This also covers Y=n−1, which cannot
close with B. At X=n−1 the only color is permanent.

These tests force the same block colors as in the original
construction. The virtual B simply checks the inherited color
through the endpoint. Thus the original timing proof applies
unchanged. The [tests](test_carry_return_masks.py) include
shortened and altered offers, compressed repetition beyond
2^50 laps and discovery through width 16.

    from carry_return_masks import Thresholds
    t = Thresholds()
    print(t.packed(19), t.work)

At n=19 this gives period 936 and pulse count 918. It copies
380 ticks with longest jump 18. The example tests the construction,
and carries no asymptotic implication.

### Literal measurements

The [audit](local_history_measure.cpp) includes the root.
The optional cap counts further nonroot ticks. At each width
the entries below are maxima of the substring ratio over sites
and lengths, also over thresholds for Q. C denotes finite colors,
W the permanent color. R and H are intermediate projections
of D included for comparison.

    g++ -O3 -march=native -std=c++17 local_history_measure.cpp -o /tmp/measure
    /tmp/measure --gaps 69
    /tmp/measure --masks 69
    /tmp/measure --idle 69

| Word | Fields | n=31 | n=69 |
| --- | --- | ---: | ---: |
| D | x,L,j,c,g | 6582/4 | 50758/6 |
| C | m | 9853/24 | 61289/30 |
| W | m | 16161/27 | 146/19 |
| R | L,b,j | 8529/9 | 54811/10 |
| A | L,b | 9525/15 | 60958/19 |
| H | m,j | 9228/11 | 57410/12 |
| Q | m,[j=k] | 10255/15 | 59629/17 |
| F | L,c | 8953/14 | 55534/17 |
| K | L,g | 5121/6 | 39428/8 |
| B | g | 5946/8 | 38993/9 |

The [audit tests](test_local_history_measure.py) independently
check the factors by sets of substrings through n=20.

## Separating the digits of the clocks

The [digit counter](carry_return_bits.py) keeps A, Q, F and the
walks from the previous section. Replace K and B by the following
five families of separate words. In each family use independent
tapes for the binary places t=0,...,w−1, where w is at least one
and is the least such integer with 2^w at least n. Write [z]_t
for bit t of a nonnegative integer z.

For time set

    p = [g>0],    u = max(0,g−1),    a = g−c.

Here p is just a bit and a is the incoming duration minus one at
a flagged discharge. The flag in this direction is L. In direction
mass replace g by x−1 and L by fresh throughout these formulas and
the table. The lists for time alone enter the growth hypothesis.

| List | On which discharges | Letter at t |
| --- | --- | --- |
| K_t | p=1 | flag, [u]_t |
| U_t | flag=1 | [u]_t if p=1, otherwise −1 |
| R_t | flag=1 | r_t |
| V_t | flag=1 | [c]_t + [a]_t |
| W_t | flag=1 | [u]_t + r_t |

The signed carry is defined by

    r_0 = p,
    r_(t+1) = floor(([u]_t + r_t − [c]_t)/2).

It lies in {−1,0,1}. Since u+p−c=a on flagged positions, it
ends at r_w=0. Omit the R_0 predictor as this bit is already
known. The K,U,R,V,W labels in this section and in the
`--digits` mode are local to the digit test.

**Claim.** With Z now calculated on A, Q, F, C and these time
lists, the whole construction still costs poly(n,Z). The previous
growth hypothesis implies this one.

Indeed each digit list is a projection of K or of the checked
(c,g) list at L=1. The latter has a small grammar under the
previous hypothesis by the addition theorem. For the new bound
the mass lists are just the reversals of the time lists by
[discharge reflection](idle-history.md#reflection-supplies-the-transfer-amounts).
At n>1 prepend the known head mass digit to each reversed K_t at
the head. The other head lists are empty. No joint timing
grammar is assumed in the digit construction.

### Verifying the arithmetic

In either direction the flag and p are known on A by a
one-step scan. Check the flags on K_t and the presence bits
on U_t against these lists. At unflagged positions the amount
equals c with the initial head mass exception. Thus F fixes its
positive bit and every corresponding K_t digit. At flagged
positions project U_t to its nonnegative symbols and compare
with K_t filtered to these flags. This also fixes [u]_t on
all flagged positions by replacing each −1 with zero.

The sum of the positive amounts is the length of K_0 plus
the sum over t of 2^t times the number of set digits on K_t.
This computes both flux totals and the unfinished span before
the adjacent checks. Count head returns using F, since head
masses after the initial discharge have x−1=c.

At a flagged position check three equalities of words at
every t, using [compressed addition](additive-history.md).

    [u]_t + R_t      = W_t
    V_t + 2 R_(t+1)  = W_t
    [c]_t + [a]_t    = V_t

Use p at the first carry and zero at the last. The last line
uses the digits sent from the adjacent site to the left on its
K_t. These are exactly the supposed incoming amount minus one.
In direction time, if the left site ends with B and the right
interval has closed, append the pending span minus one from
the left. Require a positive span in this case. If the right
interval remains open, check its observed overlap directly
against that span and append nothing. In direction mass remove
a last activation whose discharge is still pending, checking
its digits directly against the endpoint size minus pending gains
minus one. The head has no flagged positions.

Multiplying by 2^t and summing proves u+p=c+a on the flagged
positions. Conversely the low-to-high equations determine every
carry uniquely. In particular no spurious bit predictions can
survive by exchanging a carry and an incoming digit. Every
positive transfer or completed wait is positive by the +1
offset. The w-bit tests by themselves permit amounts as high
as 2^w. The timing proof above uses only the exact matching,
positivity, local equations and exterior conditions. It forces
the actual dynamics, giving the original n-dependent bounds.
Thus each digit check is polynomial and their number contributes
only a polynomial factor.

The [tests](test_carry_return_bits.py) compute the same carries
independently from low residues, alter individual bits and sums,
and check a prefix of more than 2^38 laps. To reproduce the
literal maxima below use `/tmp/measure --digits 69` or change
the width to 31. The bit index shown is zero-based.

| Word | n=31 | bit | n=69 | bit |
| --- | ---: | ---: | ---: | ---: |
| K_t | 5942/10 | 0 | 41998/13 | 1 |
| U_t | 6643/12 | 0 | 46271/15 | 1 |
| R_t | 13961/40 | 1 | 45581/30 | 1 |
| V_t | 6938/14 | 0 | 47827/21 | 1 |
| W_t | 6643/12 | 0 | 47722/18 | 1 |

At both widths the largest remaining ratio is a Q threshold.
At n=69 this is 59629/17 at site 26, threshold 28.
There is still no asymptotic bound on these maxima.

## Constant alphabet, including the gain clocks

The [gain counter](carry_return_gains.py) makes one further
replacement. Keep the digit construction except for the
numerical F=(L,c). Use the same binary places as above.
Here every separate word has **at most six letters** for all n.

### Individual gains

On every discharge use the following separate lists. Let
u=max(0,c−1), p=[c>0] and e_0=p. Define
e_(t+1)=[u]_t e_t, the binary carry in adding p to u.

| List | Letter at t |
| --- | --- |
| Gain | L, [c]_t |
| Plain | L, [u]_t if p=1, otherwise −1 in the second field |
| Increment | [u]_t, e_t |
| Head only | [c]_t, [floor(c/2^(t+1))=floor((n−1)/2^(t+1))] |

Check the L fields against A and the p bits against one another.
Check the increment's projections against Plain and the previous
carry, its xor against the gain digit, and its final carry against
zero. This gives exactly u+p=c, including c=0. The flags on
either direction of the clock check use only current or preceding
L. Hence the marked digits of c come from Gain, while Plain gives
both the unflagged positivity and the unflagged outgoing digit
of c−1 where positive. Continue to require no observed gains at
the first head discharge and to use n−1 for its outgoing amount.

At the head check the equality bits downwards. Above the highest
bit equality is true. At each step it survives just when it held
above and the current digit agrees. For n>1 a second head input
of size n is equivalent to equality at the bottom on some
discharge, since the initial c is zero. This avoids comparing
the entire numerical word to n−1.

### Summing the gains within intervals

Use two types of binary words. On a positive interval, write a
1 at the first positive tick with L=1. Before that marker emit
zeros according to the following rules.

* In the **sum word** at t, emit a zero every 2^t-th 011 gain
  within each piece, restarting the count at each discharge.
* In the **left word**, emit a zero on every positive tick
  with L=0.

For completed pieces each ends in a discharge. At fixed t,
write C_t for the sum of [c]_t over these pieces in one interval.
On the sum word the zero count for this interval should be

    S_t = sum floor(c/2^t),     S_t = C_t + 2 S_(t+1).

The left word should have S_0 plus the number of discharges
in the interval with L=0. These equalities apply to the lists
of interval totals, including a final group of completed pieces
since the last marker, possibly empty. Each C_t list is read by
grouping Gain at L=1. Group the binary words at their markers.
Apply the addition theorem to the indicated identities, with
S_w=0. The left word now gives exactly the r values needed to
check the walks. Its last group receives the pending gains
if an interval remains open.

For precision about prefixes, the total over all groups of S_t
is known numerically from the counts of gain digits. Adding the
number of closing discharges fixes the base length to read on
the sum word at t. On the left word it is the total of S_0 plus
the number of discharges. At place zero look beyond the base
for up to h zeros, stopping at the first one as in the threshold
test. This determines the pending gain count a. Check the extra
part on each sum word as floor(a/2^t) zeros and on the left word
as a zeros, followed on each by one marker exactly if a<h.
The interval identities apply to the base parts alone. Thus a
marker already seen during an unfinished 111 run causes no
boundary ambiguity.

The threshold timing proof and digit checks now apply with the
implicit c values. Conversely every new word has a small grammar
under the previous hypothesis. For the individual digits this
is a letter map on F. For the binary sums replace each F letter
by floor(c/2^t) zeros and L markers, adding at most n final
symbols. For the left word use c+1−L zeros and L markers.
The [tests](test_carry_return_gains.py) include the discovered
words, corruption checks and a compressed prefix over 2^32 laps.

    from carry_return_gains import Gains
    print(Gains().packed(13))

### A binary formulation of the same criterion

One can even state the criterion with binary words alone, using
a constant number of letter projections per word. Number an
alphabet of size s at most six from 0 to s−1. For s>2 use the
three projections

    a=floor(x/2),    b=x mod 2,    d=a+b.

Each alphabet is strictly smaller. Repeat on each until the
alphabets are binary. Small grammars on all the leaves imply
a small grammar for x by the addition theorem at each internal
node, since the joint a,b,d word determines x. The depth is
bounded by three, so the polynomial degree stays constant.
The converse follows by projection. Thus the counter still has
a polynomial bound with Z maximized only over these binary
projections. This last binary reformulation is equivalent in
growth to the constant-alphabet condition. It leaves the
subexponential growth question open.

# Finite deletion records and transport of a pile

Write A for the ordinary sweep, I for its inverse and G for A
followed by deletion of a final one. The empty eroder stays empty
and emits zero.

**Theorem.** Every h-bit G record of any Catalan row is realized by
an erodible row of width at most h, allowing the empty row. There are
O(1.73^h) such records. Given a proposed record with m zero bits, the
[constructor](mass_kernel_carrier.py) finds a witness or proves
infeasibility in O(2.4^m poly(h+1)) bit work.

The [paired version](#paired-records-and-driven-queues) gives the
same language bound with h counting pairs. It applies to all cyclic
singleton-queue words. The growth estimates are exponential and
do not give a subexponential packed count.

## A recursion on the number of zeros

Read the proposed record **backwards**, calling this word b. A
possible residual row u after the deletions must allow the following
operations in order.

* On 1 replace u by B(u) = I(u || 1).
* On 0 require u empty or ending in zero, then replace u by I(u).

Indeed G inverts these steps with the prescribed output. The question
is whether there is *any* starting u for this test. Write L_h for
the feasible reversed records of length h. This language is closed
under taking factors since one can start the eroder at any time.

Use the [erasure reflection](reverse-erasure.md) E. In the reflected
coordinates v=E(u) a 1 appends a singleton. A 0 sweeps v, requiring
the output to end in zero or be empty. This follows from
E B(u)=E(u) || 1, E I=A E, and the final bit of A E(u) being the
final bit of u.

Split v into its original prefix and an initially empty tail z.
On 1 append the singleton to z. On 0 advance the prefix by G and
call its deletion bit a. Pass a through the tail by one
[driven queue step](lazy-deletion-counting.md), requiring output
zero. This is exact by balanced-prefix coupling. In particular
if z is empty it requires a=0.

Consequently b is feasible exactly when the m arriving bits, read in
reverse order as c, can be chosen in L_m so that the tail passes
all tests. When b is all zero use the empty row. Otherwise m<h.
This proves the recursion, including the case of no arrivals.

For the width bound, by induction choose an erodible prefix v of
width at most m realizing c in reverse order. Then the original
residual u=E(v) is erodible. Reversing b from u adds h−m cells,
all by operations preserving erodibility. This proves both the
residual bound m and the initial width bound h.

## Finite growth certificate

Construct L_0 through L_16 inductively by extending feasible words by
one bit. Reject an infeasible proper suffix, then apply the recursion.
The [verification](mass_kernel_carrier_test.py) gives successive sizes

    1 2 4 8 16 31 59 110 202 365 653 1154 2025
    3521 6084 10431 17782.

On the 17782 words of length 16 keep edges deleting the first bit and
appending one bit, with resulting word in the same list. Assign weight
a for appending 0 and b for appending 1. Let M(a,b) be the largest
row sum of the 128th power of this weighted adjacency matrix. Two
integer tests, each computed by 128 matrix-vector steps from ones,
give

    100^128 M(1,1) < 173^128,      M(173,100) < 240^128.

By blocking into groups of 128, the count of length-j words passing
the length-16 restriction is O(1.73^j). Their summed weight with
zero costing 1.73 and one costing 1 is O(2.4^j). The bounded initial
word and final incomplete group cost constant factors. In particular
the first bound applies to L_j.

To decide an individual b, enumerate the arrivals one at a time,
discarding any choice with a failed tail test or a disallowed factor
in the reversed arrivals. For a subproblem with k zeros the search
therefore visits O(1.73^k poly(h+1)) nodes, including unfinished
arrival words. Test surviving full arrivals recursively with
memoization. Apart from the original call all subproblem words
have length at most m and pass the length-16 restriction. Summing
the weighted estimate proves the asserted running time. All
individual sweeps and reflections use rows of polynomial size.

Run `python3 -m unittest mass_kernel_carrier_test` for direct
G records through nine ticks, longer witness replays, and both
integer tests.

## Paired records and driven queues

Start in the [staggered sector S₁](paired-erasure-clocks.md) or
empty. The deletion bits arrive in equal pairs. Denote by J_h the
language of reversed records of h pairs, one digit per pair. Its
recursion uses the same tail test with two changes.

* On digit 1 append **two** singletons.
* On digit 0 perform two queue steps. The first arrival repeats
  the last arrival so far, or is zero at the beginning. Only
  the second arrival is new.

Indeed G² preserves S₁ or empty. The reflection E=D A^n at even
width n [interchanges the sectors](cut-time-native-fixed.md).
Thus the reflected starting prefix v lies in S₀ or is empty.
Its first sweep has terminal zero and takes it to S₁. Over the
2m required arrivals the stream has form

    0 c₁ c₁ c₂ c₂ ... c_(m−1) c_m,

meaning a zero followed by the first 2m−1 entries of the doubled
word c₁ ... c_m. These c digits in reverse order must belong to
J_m. Conversely if w realizes those paired deletions, take v=I(w).
The empty case uses v empty. This gives the required arrivals.
The reflected process stays in S₀ or empty after each digit since
both appending two ones and sweeping twice preserve this class.
Consequently the reverse construction yields an erodible S₁ or
empty witness of width at most 2h, with residual width at most 2m.

For J_0 through J_16 the same constructor gives

    1 2 4 8 15 28 51 92 166 296 525 924 1617
    2814 4871 8389 14380.

The two integer tests on this graph hold with 241 replacing 240
in the second bound. Thus |J_h|=O(1.73^h) and membership with a
witness costs O(2.41^m poly(h+1)) bit work.

**Driven outputs.** Given a queue of width W and an arbitrary
input with at most W zero bits, its output reversed belongs to L.
For a queue in S₁ or empty and a paired input, its compressed output
reversed likewise belongs to J.

To see this, write z_j for the queue after j ticks and m_j for
the number of output zeros through j. Then

    |z_j|−m_j = W−(number of input zeros through j) ≥ 0.

Start with the actual final queue and undo the output while ignoring
all leading insertions. At time j the resulting word agrees with
z_j in at least its final m_j cells. Indeed undoing a zero requires
an actual final zero and loses at most one known cell by the
[inverse cone](terminal-window-counts.md). Undoing a one appends a
cell before the inverse sweep and loses no known cells. The actual
row before removing the incoming singleton contains the required
suffix in z_(j−1) itself by the width inequality. This proves the
claim inductively. In paired mode undoing 00 uses I². Undoing 11
uses B², equivalently I² after appending 20. Both preserve S₁ or
empty.

In particular every h-bit word on a [singleton queue cycle](queue-cycles.md)
can be read at the end of arbitrarily many concatenated singletons,
using the inputs at the preceding stages of that cycle. After the
first tick these queues are in S₁ or empty, and all later bits group
into equal pairs by the [pairing rule](clock-lift-doublings.md).
Choose enough copies that the width still exceeds h. The total
number of cyclic words on **all** branches is consequently
O(1.73^(h/2)), allowing a free first and final bit. The same estimate
applies to any internal window of h ticks in those cyclic records.

## Carrying a pile to the last site

Take a prescribed suffix z of q cells and mass d. It can occur in
a Catalan word if and only if each of its length-j suffixes has
mass at most j. Put p=1+q−d, so (p) || z is Catalan. Seek a
Catalan prefix u for which

    x = u || (p) || z

is erodible. Here is a sufficient condition for the
[suffix question](terminal-motion-entropy.md#a-sufficient-condition-for-the-erodible-language)
that has an exact test. Require that a pile pass through z in one
direction under I, leaving a balanced prefix at each step.

Write z=(a) || r. Its first cell decides the operation.

* If a=0, **advance** and record 1. Then p≥2. The new triple is
  B(u), p−1, I(r). Indeed the zero is inert on its right, then
  the gate on its left produces 1,p−1.
* If a>0, **stall** and record 0. Require u empty or ending
  in zero. The triple becomes I(u), p+1, I(z)−e₀. The first
  entry of I(z) is positive, so one unit moves into the pile.
  If u ended in one, it would take a unit from the pile and
  cease to be balanced at that cut.

These are physical inverse gates. The remaining suffix still
satisfies the suffix inequalities by the Catalan condition. To
generate just the schedule one can take u empty separately at
each step. An advance costs one cell, a stall one unit of suffix
mass. Thus there are q advances and d stalls and the schedule
ends with the empty suffix and p=1.

The schedule lies in L_(q+d) exactly when the pass is possible,
by the two updates of u. On success the constructor supplies a
u of width at most d, ending the pass with an erodible prefix
followed by a singleton. Ordinary sweeps and appending a singleton
preserve [erodibility](eroding-prefix-invariant.md), so x is
erodible too. For a balanced z of length q this gives a completion
of width at most 2q+1.

### A Dyck bijection and a limitation

The schedules of all such suffixes are precisely the words with
q ones and at least as many ones as zeros in every suffix. Necessity
follows from p≥1 at every step. Reversing an advance on a current
suffix w gives (0) || A(w), and reversing a stall gives A(w+e₀).
This proves injectivity. Both classes have size Catalan(q+1).
For z use the completion (p) || z. For a schedule reverse it,
append one 1 and close with zeros to obtain a Dyck word with 1
as up-step. Removing the last up-step and subsequent zeros inverts
this construction.

For balanced z the schedules are therefore reversed Dyck words
of length 2q. At most O(2.9929^q) can pass the test by the
language bound. The exact counts at widths one through eight are

    1  2  5  13  34  88  226  572.

Even the erodible row 2020 fails. Its schedule 01001011 contains
10010, the unique forbidden word of length five. Thus the growth
bound measures this particular way of reaching the last site.
The [tests](mass_kernel_carrier_test.py) check every intermediate
triple against ordinary inverse sweeps on all feasible passes
through suffix length seven.

## The last reset between saturations

The [reset-free case](clock-lift-growth.md) extends to the last stage
of every paired drive from one positive saturation of a
[singleton branch](height-window.md) to a later saturation.
Here digits are in forward order. A digit 0 means
two idle ticks and 1 means two arrivals. Write

    P_m = (2) || O_(2m−2) || (0),      R_j = (j) || 0^(j−1).

Take a nonempty staggered queue whose first prime is shallow, drive
it by a nonempty word w of g digits, and suppose its final first
prime is P_m. Use [head resets](clock-lift-records.md), meaning
an idle pair beginning at head two. The queue stays nonempty since
the empty queue is absorbing.

**Claim.** Cut w just after the last reset, or at the beginning if
there was none. At this cut the first prime is packed R_(2b) for
some 1≤b≤m, and the rest of w is exactly

    1^(m−b) 0^(m−1).                                            (1)

Without a reset b=1. If b>1 the first prime just before the last
reset was P_1. In this case the preceding digit, if present, was
itself a reset to P_1. The endpoint index m and the word w alone
therefore determine the cut and b. Remove the last m−1 zeros,
then the maximal suffix of ones, leaving a prefix ending with the
reset digit or empty.

Every suffix of w has at least as many zeros as ones. A nonempty
suffix with equality must be 1^(m−1) 0^(m−1). Both statements also
apply with an arbitrary staggered initial queue provided its final
first prime is P_m.

### Proof

Over any suffix take h to be the starting head, and let r be the
sum of all new reset heads in it. Each arrival pair adds two, each
idle pair subtracts two, with the indicated additional contribution
at a reset. Since the final head is two,

    2 (#zeros − #ones) = h−2+r.

Equality of the digit counts thus requires h=2 and no reset.

Consider a final interval without a reset, now counting physical
ticks. At its start write l for the first prime width and h for the
head. Let A be the number of individual arrivals, so the duration
is h+2A−2. Until a reset the first prime keeps its width on idle
ticks and grows by one on arrivals. Indeed writing this prime as
the wrapping of v, its interior v changes by the
[prime identities](prime-slices.md) to the sweep of v on idle ticks
and the sweep of (1)||v on arrivals.

If A>0 let t be the one-based time of the last arrival. At the end
the interior is O_(l+A−1). Undoing through that last arrival must
restore a word beginning with a singleton. The first j inverse
sweeps of O_n give

    (j+1) || O_(n−j−1) || 0^j      for 0≤j<n,

so a positive number of inverse sweeps to such a singleton must be
at least n. Hence

    h+2A−2−t+1 ≥ l+A−1,      A ≤ t ≤ h−l+A.

As l≥h, equality holds throughout. The starting first prime was
packed and all arrivals came first. In particular any balanced
nonempty suffix starts at P_1 and has the claimed form.

Use this argument on the whole interval since the last reset.
If A=0 the same inverse ramp with j=h−2 and n=l−1 gives the
starting first prime

    (h) || O_(l−h) || 0^(h−1).

When there was a reset this word must have l=h. Otherwise its
second entry is positive, so applying I to undo the final tick of
the reset increases the head, whereas the intermediate head had
to be one. A positive entry stays positive when processed from
the right. Without a reset the initial shallow head is two, so
A=0 would give zero duration. Thus in every case l=h=2b. The
width and duration identities now give (1).

If b>1 undo the last reset from the packed prime. The first
inverse sweep gives a prefix (1,2b−1,0,0) and the next gives
(2,0) as its first two cells. The trailing zeros of the packed
prime isolate this computation from any later cells or restored
deletions. Reaching P_1 on the preceding digit is possible only
by a reset, since a positive interval without a reset ending at
P_1 was just excluded. This proves all assertions.

### Drives at old zero cuts

The [transport of zeros](height-queue.md#5-queue-boundaries-as-paths-of-zeros)
supplies such a queue at any cut of the earlier saturation by
including enough copies on its right to avoid extinction. One may
also take enough preceding copies on the left to view the same
drive as the output of a wide shallow queue. Thus if g≥13 every
such drive contains a reset. Otherwise (1) would require an initial
run of g individual arrivals, contradicting the
[sharp upper bound of twelve](height-runs.md) on that output.
In particular its **whole** idle excess is positive.

The [filter](mass_kernel_carrier.py) also checks the suffix inequalities
on the prefix just before each forced reset, where the head is two.
It gives necessary conditions only. The
[tests](mass_kernel_carrier_test.py) check all paired drives through
eight digits on staggered queues through width eight starting with
a shallow prime, including the actual reset positions and packed
prefixes.

## Two saturation intervals determine the mass

There is a consequence for the [support masks](ring-support.md) of
the [ring histories](queue-cycles.md) in the singleton tree. Use three
positive saturated levels \(a<b<c\) on one branch, allowing intervening
saturations. Repeat the tiles to the circumference of the last one.
Take the inverse ring history from level c to a. Observe one support
mask before each of the c−a ticks, with the final row unobserved.

**Theorem.** These masks determine the entire starting row, even among
rings of *arbitrary mass* on this circumference. A single interval
need not suffice. The masks from level 5 back to level 1 allow an
arbitrary extra at the head of \(P_2\).

The [support composition algorithm](ring-support.md#counting-and-composing)
thus recovers the row directly, also on compressed mask histories. It
needs no mass test or enumeration of possibilities for the extra values.
This does not bound the number of different histories.

### Which sites can carry an extra?

Consider one interval with upper tile V, lower tile W and distance D.
Here upper means a larger level, hence **earlier** in inverse ring time.
Both V and W are concatenations of shallow even primes. Let S be the
saturated height column for V. Each \(P_l\) corresponds in S to the
run \(0,2l-1,2l-2,\ldots,1\), by the
[queue formula](height-queue.md#6-surviving-eight-ticks-in-both-copies).

D is even and at least four. Indeed the column two steps above a
positive saturation has [form C(y)](height-window.md) with nonconstant
y. Saturation there would force every odd-phase one to be followed
by zero, so y would vanish. The first column above W is binary
and a lift increases heights by at most one. Thus

    max S ≤ D,          max H² S ≤ D−2,

where H is the [column predecessor](height-rows.md). In particular
every prime in V has even width at most D.

Use integer positions on the periodic line, with a cut at j just
after site j. Let h be the physical height at these cuts, normalized
to minimum zero. At each nonconstant inverse ring step

    h'_j = h_j − x_j [x_(j+1)=0] + [x_j>0]

by [parking](ring-parking.md). A free extra in the mask calculation
follows positive sites, moving one step right when the next site is
empty and staying otherwise. The last output site may be empty.
At every tick \(2j+h_j\) at the moving site increases by one, by the
displayed rule and \(h_{j+1}=h_j-1\) on a move. The starting and
ending heights are in \(\{0,1\}\). Thus over D ticks the extra moves
**exactly D/2 sites**, with equal heights at its endpoints.
A positive starting site has height one, so the endpoint in W is
positive too.

An interior one of \(P_l\) in V cannot carry a free extra. While the
sites from the prime head through this one remain positive, each
singleton with a positive right neighbor stays a singleton. The
terminal zero moves left through the ones, one site per tick. When
it reaches the selected singleton, the extra moves right onto an
empty site. This takes at most \(2l-2<D\) ticks.

Even the head of \(P_1\) cannot carry an extra. From that head write
the initial pattern as \(P_1^r P_l\), with \(r≥1\) and \(l≥2\).
Such an l exists since a ring of just \(P_1\)'s reaches all ones
in one inverse tick. Starting at the cut before this pattern,
\(HS\) begins with \(2r\) zeros and then \(2l-2\). Hence

    (H² S) at this cut = 2r+2l−4,         2r+2l−2 ≤ D.

After one inverse tick the same sites begin with

    1^(2r) || (3) || 1^(2l−3) || (0).

The extra has moved to the second one. The displayed zero moves
left through the positive run to this second site, including through
the three. Indeed a positive site with positive left neighbor
becomes zero exactly when its right neighbor is zero. At tick
\(2r+2l-2\) the extra lands at an empty site. Even equality with D
is impossible by the endpoint height calculation.

### A free path cannot pass a transported cut

It remains to consider the heads of \(P_l\) for \(l≥2\). Suppose
the endpoint in W is itself such a head, at site j. Transport the
cut just before it from W up to V. In the fixed physical coordinates
the cut moves left by one per arrival and stays on each idle tick.
It remains a zero of physical height throughout. In fact (7) of the
[zero transport proof](height-queue.md#5-queue-boundaries-as-paths-of-zeros)
gives motion \(1-d\) in the phase coordinate on drive bit d, and
the physical coordinate subtracts one per lift. Equivalently, on
a closed queue pass at this cut the extra incoming singleton, if
present, occupies the site immediately to its left. The contact
conjugator preserves the zero cuts.

The paired drive has strictly more idles than arrivals by the
[last-stage argument](#the-last-reset-between-saturations). Equality would
require the initial prime in W to be \(P_1\). Thus the cut in V is
at least \(j-1-(D/2-1)=j-D/2\), at or to the right of the extra.
In inverse time the cut moves weakly right. An extra at a site
weakly to its left cannot pass it, since at a zero cut the next
site is positive. Yet in W the extra ends strictly to its right.
This is a contradiction.

Consequently any free path across one interval must start at a
head of index at least two and end **outside** this set. It cannot
continue across another interval. With no free sites the support
summary has just one possible source, proving the theorem.
The [tests](mass_kernel_carrier_test.py) check the site restrictions
and the two-interval recovery on both branches through level 650.

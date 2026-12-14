# Comparing rank endpoints with marked site blocks

Let J(n) count the distinct [rank contact endpoints](rank-merge.md)
and U(n) the distinct [marked site blocks](mass-kernel-blocks.md)
on the packed lap. Then

    U(n) <= exp(O(sqrt(n log(n+1)))) J(n),
    J(n) <= poly(n) (1+U(n)).

Thus the two conditions for subexponential counting are equivalent.
They use different parts of the physical history. The rank test
requires both exterior boundaries free and stops at first coverage.
The site test needs only the left exterior free, and checks whether
the next marker can join the present one at an internal free cut.
The proof also connects the latter test to the
[ordered cover estimates](rank-cover-chains.md) via the comparison
for J.

## A uniform upper bound for first cover endpoints

Write J_w for the number of distinct normalized endpoints of width w.
For packed input of width n and 2<=w<=n, set

    alpha = sqrt(27/4)    if n is even,
            4             otherwise.

Then

    J_w <= alpha^w exp(-Omega(log² w)),
    J(n) <= alpha^n exp(-Omega(log² n)).

This saves more than every fixed power of the width over counting
all Catalan rows, or all possible even-sector factors in the even
case. It still gives an exponential bound. The proof works even if we pool
endpoints from **all** isolated intervals on all ordinary orbits,
using alpha=4, or only orbits in the [alternating sectors](defect-front.md)
for the smaller base. We first prove the simpler bound
J_w=O(alpha^w / w³), then strengthen it by a reversible pebble argument.

[Pruning the pebble configurations](rank-cover-pruning.md)
gives a saving exponent of
\((\log w)^2/(4\log 2)-O(\log w\log\log w)\) with natural logs.
The [duration bound](rank-cover-window.md) also controls the
number of endpoints relative to the actual packed period.

### Two simultaneous maxima

Fix a witness with outputs at times u+1 through t. Number its particles
from one through w. Put M_i equal to the largest site of particle i
among these outputs. Then

    M_i <= M_(i-1)+1    for 2<=i<=w.

Indeed at any active tick of cut i-1 its output gap is at most one.
At every other tick particle i stays put. Even if its maximum occurs
before its first active tick, it can move at most one site left on
that tick, and a left move ends at gap zero. Every cut is active at
least once. Thus at **any output attaining M_i**, the suffix starting
at particle i is Catalan after translation. The whole row is Catalan
relative to the first particle at every output, since that particle
is fixed throughout the isolation interval.

Choose a cut c making its first contact on tick t. If t>u+1, the
position q of particle c+1 is fixed on u+1 through t-1. Particle c
stays at most at q-2 on these outputs, so at t it first reaches q-1
and particle c+1 moves left to meet it. Hence particle c+1 attains
its maximum at **every earlier output**, and c attains its maximum
at t. For a one-tick witness all particles attain their maxima at t.

Choose a rank a near the middle of the larger side, explicitly

    a = floor((c+1)/2)          if 2c >= w,
        c+1+floor((w-c)/2)      otherwise.

Take an output at time s attaining M_a. Put b=c+1 for s<t, and b=c
for s=t. With i=min(a,b) and j=max(a,b), the three overlapping pieces

    [1,i],     [i,j],     [j,w]

are all Catalan after translation, even for i=j. They determine the
normalized row at s by aligning the shared particles. If s<t, advance
this row to the first positive contact at c to obtain the desired
endpoint. Otherwise it already is the endpoint. Isolation through t
justifies this replay. For counting possibilities it costs only the
choice of c and one bit indicating whether to replay.

### Counting the three pieces

A Catalan piece on k particles has at most C_k=O(4^k/k^(3/2))
possibilities. For a piece from an even-sector orbit one may replace
4 here by sqrt(27/4), even if the piece cuts a pair at either end.

To see this, use occupancies, dropping trailing zeros. Extend the
piece into an aligned sector with at most four extra particles.
The [good pairs](defect-front.md) are (0, even) and (odd, odd).
When the initial occupied site starts a pair, make it odd by adding
at most one. When it ends a pair, prepend a singleton and make the
site odd as well. If the final occupied site starts a pair, make it
odd and append a singleton. If it ends one, adjust its parity to
agree with the type required by its partner. A single occupied site
can simply be made odd and followed by a singleton. These extensions
preserve the prefix mass inequalities. Pad to the new mass with zeros.
Only a bounded number of ways to crop back are possible. The aligned
sector at width 2m has [size](paired-layers.md#which-ordinary-states-does-this-cover)
binom(3m,m)/(2m+1), proving the estimate.

The three widths sum to w+2. The two on the larger side are at least
w/4, and the remaining one is at least min(c,w-c). Multiplying their
counts and summing over the last cut costs at most

    O(alpha^w / w³) sum_(1<=c<w) min(c,w-c)^(-3/2).

The sum is bounded absolutely.

The [test](mass_kernel_rank_test.py) reconstructs endpoints from these
three pieces for every last cut on every Catalan input through width
eight, and on packed isolated witnesses through width seventeen. It
also checks extensions of every Catalan factor of every even-sector
row through width ten. The [helper](mass_kernel_rank.py) uses the
literal witness to choose the pieces.

### A line of reversible pebbles

Translate the witness to M_1=0. The differences M_i-M_(i-1) are
zeros or ones. On any run of ones put a pebble at rank i precisely
when its position equals M_i. Process each sweep in increasing rank
order, retaining the intermediate pebble configurations. Each toggle
at i requires a pebble at i-1. Indeed entering the maximum is a right
move from M_i-1 and leaving it is a left move to M_i-1. In both cases
the preceding rank has already updated to M_i-1=M_(i-1). This rule
also holds when reading the individual toggles in reverse.

Every pebble seen at an intermediate stage gives an actual maximum
on the output of that sweep, at its own rank or one rank earlier.
Only a pebble that still has to toggle off needs the earlier rank.

Here is the combinatorial fact we need. Consider m=8^k consecutive
vertices, initially empty, with any sequence of legal toggles that
visits the last vertex. Allow the leftmost vertex to toggle freely.
At some instant k+1 pebbles are present in nested intervals of
lengths m, m/8, ..., 1. More precisely, at each length h>1 we
select one pebble in the current interval. All the remaining
selections lie in one specified eighth of it, at distance greater
than h/8 from the selected pebble. There are just two choices of
the next eighth.

For h=1 this follows by the visit. Otherwise number the eighths
from one. Write A for eighths 3 and 4, B for the right half.
Stop at the first visit to the last vertex and consider the last
transition from empty B to nonempty B up to that stop. It puts a
pebble at the first vertex of B with a pebble at the last vertex
of A. From this transition through the stop B stays nonempty.

* If A stays nonempty too, recurse on eighth 8, initially empty
  at this transition. At the resulting instant use a pebble in A.
* Otherwise traverse backwards from the first subsequent empty A
  to this transition. Eighth 3 starts empty and its last vertex
  must be visited, since all of A starts empty in this direction
  and its last vertex becomes occupied. Recurse on eighth 3.
  At the resulting instant use a pebble in B.

Restriction to an eighth is legal with free toggles at its first
vertex. This proves the fact, including the distance bounds.

### Counting at many simultaneous maxima

Let d=w-1-M_w count the missing increments. For d>=log² w the
endpoint itself has occupied span at most w-log² w. Ordinary
occupancy words of mass w supported on the first s sites number
at most 2^(w+s), by evaluating their generating series at 1/2.
In the even case use the extension above with O(1) extra sites
and particles. One pair has mass series

    1/(1-z²) + z²/(1-z²)² = 1/(1-z²)².

At z=1/sqrt(3) this gives a bound O((sqrt(3))^w (3/2)^s).
Both estimates give the claimed saving.

Otherwise there is a run of ones of length at least
(w-1-d)/(d+1). Take the largest k with (2k+1)8^k fitting in
this run, so k=Theta(log w). Divide that many ranks into
2k+1 consecutive blocks of length m=8^k. If each block
initially contains a pebble, take one from every other block.
Otherwise take an initially empty block. Every rank attains
its maximum, so the reversible pebble argument applies in it.

In the latter case let h_j=8^(k-j), 0<=j<=k, be the successive
lengths. The k+1 pebbles yield distinct actual maxima in one
output. Shifting a selection back one rank if needed leaves
distances at least h_j/8 between selection j and all later
selections. In spatial order the k gaps between selected ranks
include one of length at least h_j/8 for each 0<=j<k. Indeed
each outer selection lies entirely to one side of the remaining
interval. Even after the possible shifts, it adds just one gap
to the list for the inner selections.

Use the k+1 maxima to split the row into k+2 overlapping Catalan
pieces, whose lengths sum to w+k+1. A maximum certifies the
entire suffix after translation, so all these pieces satisfy
the earlier counting bounds. For the k interior pieces the
denominators contribute at least

    product_(j<k) (h_j/8)^(3/2).

Choosing the initial interval and the last cut costs a polynomial
factor. As before a single bit suffices to tell whether to replay
from this output. Choosing the recursive eighths and the possible
shifts costs exp(O(k)), and the positions themselves cost at most
product_(j<=k) h_j. Combining gives

    alpha^w poly(w) product_(j<k) h_j^(-1/2)
        = alpha^w exp(-Omega(log² w)).

In the initially occupied case there are at most m^(k+1) position
choices and each interior length is at least m. This gives
the same bound. Summing over widths proves the assertion for J(n),
using the exponential saving from alpha^w alone for w<=n/2.

The [extractor](mass_kernel_rank.py) follows individual toggles
and reports the resulting maxima on one output. The tests include
both directions of the recursion on lines through length 512 and
the rank sweeps of the packed ramp through width 321.

## Charging each site block to a rank endpoint

Take an occurrence of a block counted by U. It begins at phase s,
extends from site l through h, and ends with a singleton pulled on
the next sweep. Write T for the time at which its marker arrives
at l. The left rank exterior is free through T when present. Indeed
site l stays positive with zero outputs at l-1. Let a,b be the
first and last ranks in the block, numbered from one.

Every rank cut from a through b-1 has had a contact by T.
The [descending scan](mass-kernel-cover.md) from b reaches a
at that time. The mass strictly before the marker first falls
below a when the marker arrives at l. This takes at least b-a
ticks since the starting pile is a singleton and that mass
decreases by at most one unit per tick.

Extend the range to the right for as long as each additional cut
has had a contact in the same interval. Both exteriors of the
enlarged range are free throughout. Its first full contact cover
ends at a time t<=T, giving a row counted by J. All these times
lie within one packed lap since a marker must arrive by the
packed root.

Fix the normalized endpoint row. Every assigned interval up to
this endpoint belongs to the **same backward history** of the
isolated ranks. Each range evolved independently and its first
site stayed fixed. Ordinary sweeps are invertible after padding to
n sites, so one longest assigned interval contains all the shorter
ones when their endpoints are aligned. There is one possible
assigned site block per launch phase and relative launch site h-l.

Partition by this relative site and by the relative marker position
at the cover endpoint. The [finite interval lemma](mass-kernel-groups.md)
applies to each list, with width plus mass at most 2n.

* A marker already at relative position zero at t arrived exactly
  then because t<=T.
* Two launches cannot meet at an internal site with its preceding
  cell empty throughout the required output interval. Such a
  meeting would also occur inside the earlier launch's actual
  physical range, by independence through t. All intervening
  pulls at the launch site would send their markers to that same
  meeting. This gives an affordable larger endpoint, contrary to
  the test defining U.

The polynomial number of parts per endpoint and the lemma give
the first bound.

## A sufficient set from the wall table

In the reverse direction we construct a sufficient set in the
[sense of the merge counter](rank-merge.md#what-would-suffice-to-prove-sparsity).
Every interval on which all cuts of any one contiguous rank range
have contacted must have some output whose restriction to that
range occurs as a factor of a supplied row. Here a factor selects
a contiguous range of particles and translates its positions.
Isolation of this test range is unnecessary.

Use the [debit counter](mass-kernel-debit.md) with its table
after counting one packed orbit. Each cached single step or
move represents a time interval in the corresponding site block.
Its initial site is the true head or has a free left exterior
through the interval. Interpret cached powers as concatenations
and lifts as their projected paths. The
[physical occurrence proof](mass-kernel-blocks.md#every-recorded-subrow-is-charged)
gives the following useful property for this interpretation.

> Every actual active pull from any site h has a direct single
> step representing the interval to the next active pull from h.
> It uses some left endpoint l<h, with l=0 or cell l-1 empty on
> all outputs of that interval.

Here a representation can use a smaller left endpoint of the
spatial block than a query being tested. The right end remains
the actual site h. The property also holds for nonsingleton
pulls, and by periodicity for intervals wrapping at the root.

Supply the packed row itself, and the following rows per cached
request. The coordinates refer to the sites of that request.

* For a move or a single step, include its initial and final
  rows through h.
* For a direct step include the first output and every output
  during the consecutive injections into h, including the first
  one.

The endpoint address determines the prefix strictly before h.
At an injection this prefix is also determined by the step key,
since the [wall rule](wall-cut.md) gives it independently of the
right tail. The first output has h empty. Wherever the actual
terminal pile could depend on an external tail, enlarge that pile
to use total mass n. This retains every possible actual row as a
factor. Since there are at most n injections, the size of the
supplied set is polynomial in n times 1+U(n), by the wall table
bound. Only the existence and size of this set are needed.

## Why the set is sufficient

Fix a nonempty interval of output ticks and a rank range all of
whose internal cuts have contacted in that interval. Start with
the outer walk, whose site span contains every chosen particle
at every output. The argument descends through represented
intervals while maintaining this containment.

At a time concatenation, an output at a shared endpoint supplies
the factor. Otherwise the chosen interval is inside one piece.
The same reasoning applies to a walk of many moves, or to a
cached power. We analyze the remaining two cases.

### A lifted step or move

At the pivot i, cell i-1 stays empty on all outputs and i stays
positive. Thus there is a fixed free rank cut. The range must
lie on just one side of it. On the right descend into the
projected path.

On the left, **restart at the physical site i**. No active pull
from i occurs on the chosen ticks, since it would leave i-1
positive. Hence those ticks lie in one interval between successive
physical pulls from i. Use the direct single step representing
that interval. If its left endpoint l is positive, the same
free-cut argument again puts the range wholly on one side.
On the left restart at l, and on the right use this step.
Every restart decreases the absolute right site, so this also
handles left trajectories omitted entirely by the lift.

### A direct single step

Write x=(p,v) for the address, m for the mass and a=m-B(p).
The first output and all injections have been supplied. In the
remaining initial part h is empty. In the final idle part h-1
is empty, h is positive and the intervening rank cut is free.
In either part the chosen particles are therefore below h, unless
all are at h in the idle part. The latter case uses the packed
row. The empty address has only the first output and injections
before the supplied endpoint.

For particles below h the recursive calls cover the necessary
ticks. This follows directly from the
[one-step formulas](mass-kernel-debit.md#one-step), with phases
measured from the start of the step.

* For v>a the step ends at a+1, with injections at phases 2
  through a+1. No uncovered part remains.
* For 0<v<=a, injections are at 2 through v+1. The shorter
  step starts at v+1 and lasts through the end of the parent,
  since its time is D+L and the parent ends at v+D.
* For v=0 the shorter path starts at 1 and runs to 1+T, where
  T is the elapsed time to the first old result z. If g(z)>0
  the parent already ends at 1+T-g(z). Otherwise the further
  step starts at 1+T, has duration D+L and covers the parent
  end at T+D.

Thus we can descend into shorter intervals in the spatial
coordinate, using the supplied endpoint if the chosen ticks
straddle two requests. All descents decrease the right site or
increase the left site with the right site fixed. The resulting
set is sufficient, giving the second bound by the merge theorem.

## Checks

The [literal comparison](mass_kernel_rank.py) assigns each
distinct block to a rank endpoint using full packed sweeps.
It also constructs the sufficient rows by explicit decoding.
These diagnostic calculations can take much longer than the
counters themselves. Run `python -m unittest mass_kernel_rank_test`
to compare charges with J through width 18 and check sufficiency
at every range and time through width 19.

## A limitation of fixed central bands

One might try to bound a single [cover chain](rank-cover-chains.md)
at a time using a fixed fractional margin so every split loses a
fixed fraction of the particles. Even if tested on **prefix ranges
only**, this would already bound the packed period itself.

For each c>=2 take the first c ranks during one maximal interval
of free outputs at cut c, using the full lap for c=n. Set
b=ceil(c/4). From the start, scan contacts strictly down from cut
c-b to b and restart after each complete scan. Let S be the largest
number of complete scans in any one such interval. Their input
rows are distinct. At c<n the right head stays fixed and the
isolated prefix must eventually reach one site before it. Repeating
a state before that first contact would make the hit impossible.
At c=n use primitivity.

Writing L(c) for the longest such interval and L(1)=0,

    L(c) <= c(S+1) (1+max_{b<=i<=c-b} L(i)).

Indeed each complete scan or final attempt consists of at most c
waits before a contact. Each wait uses only free outputs of its
own cut, followed by at most one contact tick. With
a=ceil(log_2(n(S+1))), iterate to prefix size at most a. There
L(c)<=4^c by the distinct Catalan inputs. Thus

    log p <= O(a log(1+n/a)).

This uses O(1+log(n/a)) levels when a<n, and the Catalan bound
otherwise. Hence S=exp(o(n)) if and only if p=exp(o(n)). The same
holds with any fixed margin fraction strictly between zero and one
half, capping the margin at floor(c/2) for small ranges. This
explains why the growing **sublinear** margins in the
rank criterion matter.

## Counting only the exits on the right

There is a different sufficient condition using one-sided bands.
It separates the diversity across many isolated intervals from the
cost of handling a **single** interval. Only at certain right
exits do we need to pool rows across intervals.

Number cuts by the count of ranks to their left. Choose a positive
integer T. At a contact on cut h on tick v, let s be the previous
contact there, using zero if needed. If v-1-s >= T, form the largest
range ending at rank h in which every internal cut had a contact on
ticks s+1 through v-1. Retain the normalized row of this range at
v-1 if it has at least two particles. Let E(T) count **distinct**
retained rows, pooling all h. Each long free interval yields at most
one row. No condition is placed on the behavior past the right edge
of this range.

For the second statistic take an integer B>=1. In each maximal
interval with both exterior cuts of a range of width w>B free,
start at its initial phase and take successive greedy covers of the
local cuts

    B, B+1, ..., w-1.

Stop when the next cover would exceed the interval. This includes
the whole lap for the full range. Assign each complete link to the
**rightmost** cut c in the band that received its first contact on
the final tick of that link. Let d_c be the number of different
normalized starting rows assigned to c in this one chain. Put

    theta(B) = max log(1+d_c)/c,

maximizing over cuts, ranges and individual maximal intervals. Use
zero for an empty maximum. The cutoff on the left will pay for
recursive steps that discard at least B particles.

**Theorem.** With natural logarithms and
lambda = theta(B) + 6 log(B+1)/B,

    E(T) <= n^2 J,
    J <= poly(n) (1+T) (1+E(T)) exp(O(B) + lambda n).

Thus it suffices to find T and B with

    log(1+T) = o(n),       log(1+E(T)) = o(n),
    B -> infinity,         B = o(n),         theta(B) = o(1).

The [merge counter](rank-merge.md) needs neither parameter. The
condition on d_c allows more distinct links for large c. It also
allows completely different chains in different isolated intervals.
The fractional-margin obstruction above does not apply to this
estimate. Here a wait at cut w-1 can account for almost the whole
duration, yet its contribution to the recursion on suffixes
discards w-1 particles.

### Catalan restriction and inverse histories

Every isolated range with all internal cuts covered has a Catalan
normalized row from the initial phase onwards. Otherwise choose the
first normalized particle i starting strictly past i-1. Its preceding
i-1 particles form a Catalan row. Their isolated evolution stays at
sites at most i-2, so cannot contact particle i. The independent
evolution therefore persists across that cut, a contradiction. This
also applies to every retained row for E(T).

For any retained row extend the range under the union of contacts
through v, including the contact at h. Its new exteriors are free
from s+1 through v. The resulting range has its first complete cover
at v since h was previously missing. Its normalized row there is in J.
One inverse sweep on this larger range gives the retained row as a
factor. This proves E(T) <= n^2 J.

Among all occurrences of each retained row choose one with the most
ticks v-1-s. All shorter histories align with the end of this one by
invertibility of the isolated sweep. Include the whole packed lap as
one further history, to deal with ranges ending at n.

### Enlarging a witness

Fix a range with a witness for J on ticks u+1 through t. Extend its
right edge across any cuts that already had contact on these ticks.
If the right edge is now n, stop. Otherwise let v be the first contact
at the right edge after t. Such a contact exists by the packed root.

* If v-t > T, stop.
* Otherwise extend the time to v and absorb the new contact and all
  further consecutive cuts already contacted since u. Repeat with
  this later time.

Let t' be the final time. Each advance absorbed at least one rank, so
t' - t <= nT. Extend to the left as well, across all consecutive cuts
contacted on ticks u+1 through t'. The enlarged range still has its
first complete cover on the last tick. This follows from the original
witness if there was no time advance, and from the last newly absorbed
contact otherwise. Its exteriors are free over the whole interval.

At the right edge h<n the previous contact s satisfies s<=u and
v-1-s >= T. Our enlarged range is a **suffix** of the range retained
at v-1. It has a first complete cover in the corresponding inverse
history, since the latter includes all ticks u+1 through t'. For
h=n use the packed history directly. Given the normalized enlarged
endpoint at t', a choice of at most nT inverse steps and a contiguous
factor recover the original row. It remains to count first cover
endpoints on suffixes of each history.

### Bounding suffixes of one history

Let F(w) bound the number of distinct normalized first complete
endpoints on all suffixes of one isolated interval of width w. Require
the suffix's left exterior, if present, to stay free during its
witness. The interval itself can be any subinterval of a maximal
isolated interval. Take the maximum over such intervals. For w<=B,
the Catalan restriction gives F(w) <= sum_{j=2}^B 4^j.

For w>B use the chain of the containing maximal interval. Each link
endpoint in the chosen interval accounts for at most n^2 suffix rows
per distinct link start. Indeed if this endpoint falls on a tick of
a witness, the normalized full row there and the chosen suffix
determine its output immediately or at the next contact of some
still missing internal cut. The row at the link endpoint is determined
by its start. The remainder of the witness is isolated.

Any remaining witness lies entirely before the final tick of one
link or in the final incomplete segment. In a link assigned to c,
that cut is free on all these earlier ticks. The suffix must therefore
be wholly to its right, permitting recursion on width w-c. Repeated
starts give the same entire link and need only one such recursion,
even for partially used links. In the final segment take any still
missing cut c>=B, costing at most one more recursion. These
restrictions can be made in the full maximal interval, so extra
boundary pieces cause no additional cost.

Consequently, using the d_c of the chosen chain and writing c_* for
the cut in the final segment when present,

    F(w) <= n^2 sum_c d_c + sum_c d_c F(w-c) + F(w-c_*).

For clarity, take a chain attaining the maximum on the left and omit
the final term when its segment has no ticks. With
delta = 6 log(B+1)/B,

    sum_c d_c exp(-lambda c) + exp(-lambda c_*)
      <= sum_{c>=B} exp(-delta c) + exp(-delta B)
      <= (B+1)^(-6) (2 + 1/delta) < 1/2.

Induction now gives F(w) <= (2 n^2 + 4^(B+1)) exp(lambda w).
There are at most 1+E(T) histories and at most (1+nT)n^2 choices
for the inverse steps and factor. This proves the theorem.

### An equivalent condition with no choice of margin

Take the same greedy chains at **B=1** and let D denote the maximum
number of distinct complete link starts in any one maximal isolated
interval. Then, for n>=2,

    D <= 1+J,
    log(1+J) <= log(1+T) + log(1+E(T))
                + O(sqrt(n log(n(1+D)))).

In particular J is subexponential if and only if D is subexponential
and E(T) is subexponential for some T=exp(o(n)). This replaces a
bound on the diversity of repeated covers **pooled across intervals**
by a bound on each individual chain and one set of right exits.
No subexponential estimate of these two statistics is proved here.

For the first inequality all starts after the initial one belong to J.
For the second, a complete link assigned to c has duration at most
4^c. Indeed the full band guarantees a Catalan input, so the first c
particles form an isolated Catalan prefix until the joining tick.
If the link takes more than one tick, their last particle must first
reach one site before the fixed right head on that tick. A repeated
input before the hit would prevent the hit forever. The one-tick
case satisfies the bound as well.

Fix an integer k>=1. In the suffix recursion enumerate every phase
of each link assigned to c<=k, at most 4^k phases per distinct
start. Each remaining complete link discards at least k particles.
The one incomplete segment need only discard a single particle.
With f(w)=max_{j<=w} F(j), using zero for w<=0, we get

    f(w) <= f(w-1) + n^2(1+D)4^k + D f(w-k).

Summing removals of one particle gives

    f(w) <= n^3(1+D)4^k + nD f(w-k).

Iterate at most ceil(n/k) times and take
k=ceil(sqrt(n log(n(1+D)))). This gives the claimed logarithmic
bound after including the histories, shifts and factors as before.

## Removing the pooling across intervals

There is a criterion that never compares two different free episodes
of a left boundary. Fix a range of ranks a+1 through b. Take a single
maximal interval with cut a free, using the whole lap at a=0. The
right cut b may close and reopen many times in this interval. Let P
be the maximum number of distinct normalized J endpoints of the fixed
range in the interval, maximizing over both choices. As usual the
right exterior must be free throughout each individual J witness.

**Theorem.** For n>=2,

    P <= J,
    log(1+J) <= O(sqrt(n log(n(1+P)))).

The distinction from D is important. Both D and P fix the rank
range and count within one interval. D stops at the first contact
on either side, while P allows many interactions on the right.

### Expanding a witness to the left

Let f(w) be the largest number of distinct J endpoints, over **all**
contained ranges and witnesses in any one isolated interval of at
most w ranks. Use zero for w<=1. Take such an interval on ranks l+1
through h, ending at phase U. Choose a witness on ranks a+1 through b
and ticks s+1 through t. Define r to be the rightmost cut between
l and a inclusive with no contact from s+1 through U. At least l
works, including when l=0.

For each possible r there is a fixed terminal interval of free ticks
at r ending at U. It contains every assigned witness. All cuts from
r+1 through b-1 must have contacted by U starting from s. Let u be
the first time this is true. Then u>=t since one of the original
internal cuts first contacted at t. Extend the right edge b to d
across every consecutive cut already contacted since s through u,
stopping at h if needed.

The normalized row y on ranks r+1 through d at u is now a J endpoint.
Its entire witness belongs to the fixed free interval at r. For each
pair r,d there are at most P distinct y. Fix an integer k>=1.

* If u=t the desired row is a factor of y.
* Otherwise some cut c with r<c<=a received its first contact at u.
  Put i=c-r. The isolated history ending at y has a Catalan input.
  By the same first-hit argument as for D, u-s <= 4^i. For i<=k we
  can recover the original row by at most 4^k inverse steps and a
  factor.
* For i>k choose one longest assigned history with this r,d,y,c.
  The others align with it by invertibility. From its initial phase
  until the tick before u the ranks c+1 through d are isolated.
  Every assigned witness lies in this smaller interval, so costs
  at most f(w-k) distinct rows in total.

There are at most n^2 choices of r,d and at most n choices of the
last cut per endpoint. Thus

    f(w) <= n^2 P (n^2 (1+4^k) + n f(w-k)).

Take k=ceil(sqrt(n log(n(1+P)))) and iterate at most ceil(n/k)
times. This gives the bound on J=f(n). In this argument a new left
edge is chosen inside a single earlier history. Consequently the
recursion never pays for a union across different episodes at
that edge.

### Keeping only long right exits inside the same interval

One can still discard short exits. Fix a,b and a single maximal
interval L+1 through U with cut a free, as for P. Record the
normalized row on ranks a+1 through b just before a contact at
cut b on tick v<=U. Require b<n and some s>=L with

* v-1-s >= T,
* cut b free on s+1 through v-1,
* all internal cuts contacted on these same ticks.

Let R(T) be the maximum number of distinct records for one such
choice. Then

    D <= 1+P,      R(T) <= n P,
    P <= n^2 D (1+R(T)) (1+nT).

Indeed D uses J endpoints after the initial start. For R(T), extend
to the right across all cuts contacted since s through v. This
gives a J endpoint with the same left edge in the same interval,
since cut b was missing. There are at most n possible new right
edges. An inverse sweep gives the recorded prefix.

For the last inequality, start with a witness counted by P. Absorb
contacts to its right as in the earlier enlargement with delay T,
stopping also if the next contact would exceed U. The left edge
stays fixed. For each resulting right edge h there is either a record
counted by R(T), or a single possible anchor given by the row on
ranks a+1 through h at U. In either case one longest inverse history
contains all assigned histories after alignment.

In this history we need only first complete endpoints on the whole
range a+1 through h. Each such witness contains a complete greedy
link endpoint in the chain of the containing maximal isolated
interval. Otherwise some cut would be missing. Given the row at
that link endpoint, the desired endpoint is immediate or at the
next contact of one of at most n-1 cuts. Thus there are at most n D
possibilities. There are at most n choices of h and at most 1+nT
choices for undoing the delay before taking the required prefix.
This proves the inequality.

In particular J is subexponential if and only if D and R(T) are
subexponential for some T=exp(o(n)). Both tests now concern one
interval at a time. Neither estimate has been proved on the
packed family.

### Measurements

The [literal scan](mass_kernel_rank.py) uses the complete lap. The
threshold 436 skips free intervals of length at most 435, including
the long free interval in the [sixteen-site kernel](wall-kernels.md).

    from mass_kernel_rank import Lap, chain_maxima, local_peaks, right_exits
    lap = Lap(35)
    print(chain_maxima(lap, 1)[0])
    print(chain_maxima(lap, 4))
    print([len(right_exits(lap, t)) for t in (1, 32, 436, 4096)])
    print(local_peaks(lap, (1, 32, 436, 4096)))

| n | D | theta(4) | E(1) | E(32) | E(436) | E(4096) |
|---:|---:|---:|---:|---:|---:|---:|
| 25 | 45 | 0.576 | 61 | 6 | 2 | 0 |
| 27 | 49 | 0.486 | 114 | 8 | 2 | 0 |
| 28 | 91 | 0.439 | 83 | 2 | 0 | 0 |
| 29 | 55 | 0.708 | 433 | 21 | 2 | 1 |
| 30 | 45 | 0.439 | 44 | 4 | 1 | 0 |
| 31 | 295 | 0.708 | 3733 | 261 | 49 | 4 |
| 34 | 45 | 0.439 | 103 | 11 | 5 | 2 |
| 35 | 270 | 0.708 | 8254 | 529 | 98 | 9 |

For comparison, these maxima fix a single interval at the left edge.
The slice attaining P uses zero-based, half-open rank indices. The
other columns can use different slices.

| n | P | Slice | R(1) | R(32) | R(436) | R(4096) |
|---:|---:|:---|---:|---:|---:|---:|
| 25 | 57 | [0,16) | 10 | 2 | 2 | 0 |
| 27 | 63 | [0,27) | 10 | 2 | 2 | 0 |
| 28 | 114 | [0,28) | 10 | 1 | 0 | 0 |
| 29 | 76 | [16,29) | 18 | 4 | 1 | 1 |
| 30 | 57 | [0,16) | 10 | 1 | 1 | 0 |
| 31 | 447 | [0,31) | 62 | 28 | 16 | 2 |
| 34 | 57 | [0,16) | 10 | 3 | 2 | 1 |
| 35 | 386 | [0,35) | 82 | 32 | 17 | 2 |

The tests compare the chain statistics against direct first-contact
times through n=16. Through n=19 they compare retained exits and their
longest witnesses with explicit intervals, then check the shifted
suffix and original factor of each first cover endpoint. They also
compare P and R(T) against separate scans per pair of cuts.

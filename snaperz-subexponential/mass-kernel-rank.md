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

### Measurements

The [literal scan](mass_kernel_rank.py) uses the complete lap. The
threshold 436 skips free intervals of length at most 435, including
the long free interval in the [sixteen-site kernel](wall-kernels.md).

    from mass_kernel_rank import Lap, chain_maxima, right_exits
    lap = Lap(35)
    print(chain_maxima(lap, 1)[0])
    print(chain_maxima(lap, 4))
    print([len(right_exits(lap, t)) for t in (1, 32, 436, 4096)])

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

The tests compare the chain statistics against direct first-contact
times through n=16. Through n=19 they compare retained exits and their
longest witnesses with explicit intervals, then check the shifted
suffix and original factor of each first cover endpoint.

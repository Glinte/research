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

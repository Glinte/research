# Exact cost parameter from pairs of marked pulls

Here is a physical statistic U(n) of the packed lap. The
[debit counter](mass-kernel-debit.md) computes the period, positive
terminal visits and physical pulse count in

    poly(n) (1+U(n))

bit operations. Moreover its table contains **exactly** U(n) fresh
addresses without an affordable pivot. The statistic uses site
intervals with unrestricted right exteriors. The related
[rank merge count](rank-merge.md) uses isolation on both sides.

## Statistic

For each active pull from site h at phase s, put a marker on h
just before that pull. It follows its pile left on every active
pull, staying on other ticks. Write r_i for the phase of its pull
from site i, for 1<=i<=h. In particular r_h=s. Repeat with the
**next** active pull from h to obtain r'_i, including when its pile
has more than one particle.

Consider a left endpoint q with 0<q<h. It is eligible if the output
cell q-1 is empty on ticks s+1 through r_q. Call it affordable if
it is eligible and r_q=r'_q. Always allow endpoint 0.

When the starting pile at h is a singleton, record the input
subrow on sites q through h for each eligible q or q=0 such that
**no strictly larger endpoint is affordable**. Let U(n) count
distinct recorded subrows, pooling sites, phases and lengths.
For n=1 take U=0.

The [literal census](mass_kernel_blocks.py) scans a lap backwards.
A positive input cell becoming zero identifies an active pull.
Keep the route of the next active pull at each site and the first
positive future output time of each cell. At a pull from h the
route is the stored route from h-1 with the present phase appended.
The packed root terminates every earlier marker, so no route past
it is needed. A second pull after that root cannot share an earlier
marker pull.

## A projection property

By the [forward criterion](mass-kernel-forward.md), for any active
pull the tests above are exactly eligibility and affordability at
the corresponding digits. This also holds with an arbitrary tail
to the right, by the [physical cut rule](wall-cut.md). The duration
and prefix at the next active pull are unchanged, and the marker
route uses only the prefix. For eligible q the subrow at q through h
is a wall departure in its own coordinates. Its address consists
of the digits after the pivot. For singleton h this address determines
the entire subrow, by appending one to the decoded prefix.

For each eligible q, eligibility and affordability at **every**
larger endpoint are the same in the suffix projection as in the
original address. Eligibility follows from the schedule and free
time truncation. For affordability one can use the single step
test on the still shorter suffix, with the same digit budget in
both problems. In particular, when trying pivots from right to
left, every projected trial, including the first successful one,
starts with no affordable pivot of its own.

After a maximal lift the pivot remains eligible. Unless an old
endpoint was reached, the pivot is now unaffordable. Any later
affordable pivot would imply coalescence also at this one. Thus
consecutive maximal lifts in a walk have strictly decreasing pivot
positions, even when new eligible cuts appear.

## All table entries have physical occurrences

A call at a physical departure on sites l through h, with address
x and remaining debit w, has the following guarantee. The block
starts at the true left boundary or cell l-1 has zero output for
at least

    w+|C_x|,       |C_x| = 1+len(x)+sum(x)

ticks from the call. Its mass m is the current mass on those
sites. The true right tail can be arbitrary. The outer call has
this guarantee. A projected trial or projected interval uses
exactly its pivot digit as w, so its required time is the eligible
clock, inside the caller's guarantee.

For a successful step from x to y, of time t and debit d,

    t + w-d + |C_y| = w + |C_x|.

Thus the guarantee propagates along the walk while the mass stays
fixed. For a fresh endpoint it does stay fixed, since the returning
pile receives just one injection and there is no spill. Stop a
walk upon reaching an old endpoint, as in the algorithm.

We verify the other calls, from the direct recursion. Denote the
next lower site h-1 by j. For x=(p,v) its first active pull after
the current one is at phase 1+v relative to the start. A call
there with budget w has the required horizon since
|C_x|=1+v+|C_p|.

* For v>m-B(p) there is no such call. For 0<v<=m-B(p) the mass
  through j at its pull is m-v. In fact j emits one unit in each
  of the v preceding ticks after receiving the initial pile.
  To see this, tentatively subtract all v emitted units. Each
  preceding-site push cancels one subtraction and each idle tick
  decreases the pile by one. The final pile would be
  m-v-B(p)+1>=1, so the proposed emissions were possible.
* For v=0 the mass through j is m, with site h empty. Follow
  the walk at j until the first old endpoint z. Each intervening
  fresh endpoint retains mass m. For g(z)=0, the old run begins
  with one injection and has m-B(z) further consecutive injections.
  Each of the latter sends one unit onward to h. Thus the
  additional call at z starts on a singleton with mass B(z)
  through j. The telescoping equation gives the remaining
  guarantee also for this call.

These arguments work for unsuccessful searches. A substep over its
limit stops that search immediately, and later calls require only
the successful preceding substeps. Composing known powers creates
no new single-step requests. This proves the guarantee by induction.
Every fresh table key without an affordable pivot is consequently
a recorded physical subrow, by the projection property.

## Every recorded subrow is charged

For this direction expand cached paths conceptually into their
direct steps, including the projected paths representing lifts.
We claim that every physical active pull at every site h has a
direct step representing it. This step starts at the true left
boundary or at a left endpoint affordable for that pull. This
claim also includes nonsingleton pulls.

The outer walk represents every pull at h=n-1. Replacing a
successful lift by its projected steps preserves the claim.
Indeed, each step it covers is affordable at the selected pivot,
and a further projection uses an affordable larger endpoint by the
projection property. This replacement stops since widths decrease.

Descend from h to j=h-1. Consider the interval from one h pull to
the next, represented by a direct step as above. If the representing
left boundary is positive, it remains free until the two h markers
have both reached it. There are no pulls from that boundary in the
interval. For any j pull in the interval, both it and its next
j pull are no later than the second h marker's pull from j.
Their markers therefore also reach this boundary before it is
pulled. Hence it is affordable for the j pull.

The direct formulas cover every j pull in the interval. Use D and
T as in the [recursion](mass-kernel-debit.md).

* For v>m-B(p), the interval ends before 1+v. For other positive
  v the one j call at 1+v is followed by the h pull at v+D,
  before the next j pull.
* At v=0 the lower walk starts at phase 1. The first old endpoint
  z occurs at 1+T. For g(z)>0 the h pull at 1+T-g(z) lies after
  the last lower step started and before z. For g(z)=0 the further
  step at z starts before the h pull at T+D and finishes after it.

Each lower path can again be expanded into direct steps. This
proves the claim down to h=1.

For a singleton h its direct step has no affordable pivot. Its
left endpoint is therefore the rightmost affordable one, or 0
if there is none. Its own address enters the table, and every
eligible larger endpoint is tried as an unsuccessful projection.
Each of those trials also has no affordable pivot and enters the
table. These are precisely the recorded blocks.

## Accounting

A direct step has at most one old child key, since a further step
at z always uses mass B(z). These children decrease width. Thus
there are at most n U distinct old keys, starting the chains at
fresh direct keys. Each direct key gives at most two single-step
children and one fresh walk start. Additional single-step trials
and starts of projected walks have no affordable pivot, so already
belong to the U keys.

In each walk, between direct moves and after the walk start, at
most n consecutive lifted moves occur. A move, if completed, has
a deterministic endpoint independent of the caller's debit limit.
Hence the number of distinct move keys is polynomial in n times
1+U. The same holds for all single-step keys and pivot choices.
The top walk ends on its first return, so its successive input
keys are distinct.

For clarity, repeated clipped searches do not require a separate
bound on the number of budgets. Charge once per new pivot choice,
successful step, successful move and completed power cell. A choice
makes at most n trials. Each walk through known moves uses only
polynomial work between new entries. Indeed the largest affordable
known power leaves fewer known affordable moves than it consumed,
unless already clipped at an old endpoint. An unsuccessful power
lookup follows one descending chain of missing halves, apart from
newly completed cells. All digit sums, single-step times and
budgets have O(n) bits by the finite composition bound. A path
under its limit has time at most the initial digit sum plus that
limit, so only O(n) power levels are needed.

Apart from the charged calls, a failed direct attempt has at most
one failed child requiring further work. It stops at its first
failure. A walk can have many successful new moves, already charged,
and at most one failed final move. A failed move tries at most one
direct step after the choice. Thus deleting the charged calls from
the recursion leaves failure chains of length O(n), by strict width
decrease between direct steps. The charged calls start only
polynomially many such chains per entry, proving the bound.

## Examples

These counts start with empty tables. The last column also agrees
with the literal scan. The number of outer moves alone would miss
most of the work.

| n | Period | Terminal runs | Outer moves | U(n) |
|---:|---:|---:|---:|---:|
| 25 | 3753 | 649 | 44 | 214 |
| 27 | 5634 | 1290 | 44 | 290 |
| 29 | 11279 | 173 | 30 | 1381 |
| 30 | 4702 | 108 | 14 | 127 |
| 31 | 115318 | 7168 | 174 | 14036 |
| 32 | 6590 | 258 | 22 | 166 |
| 33 | 36536 | 810 | 96 | 8602 |
| 34 | 8920 | 3492 | 14 | 224 |
| 35 | 201661 | 19586 | 136 | 28874 |

Run `python -m unittest mass_kernel_blocks_test`. Tests compare
the exact key sets through width 31 and the decoded subrows through
width 19. A subexponential upper bound on U remains open.

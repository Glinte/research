# An exact wave interaction with an arbitrary suffix

The [single-wave formula](bounded-four-waves.md) extends to one genuine
interaction with an arbitrary suffix. The suffix head is absorbed by
the returning wave. Its mass changes the returned packet, but not the
round-trip clock. The computation reduces to two ordinary power queries
on the suffix and its tail, with an exact terminal-count identity.

This note gives a parameterized transformation, not a complete counter.
The [packet-return extension](packet-return-counter.md) now handles
arbitrary returned packets and counts full cycles when k>=m+2.
The initial prefixes still lie in the noncanonical color-one sector.

Code: [wave_suffix_return.py](wave_suffix_return.py).
Checks: [test_wave_suffix_return.py](test_wave_suffix_return.py).

## 1. Domain and theorem

Let B_(k,s), k>=4, denote the primitive silent three-cycle background
from [the bounded-three theorem](bounded-three-cycles.md), with phase
s modulo three. Use zero-based coordinates. For a nonnegative word z
of width m>=1 require

\[
\sum_i z_i=m-1,\qquad
\sum_{i<j}(z_i-1)\ge-1\quad(1\le j\le m).                \tag{1}
\]

Equivalently, z+e_0 is a Catalan state of width m. Then

\[
x=(B_{k,0}+e_0)\Vert z
\]

is a Catalan state of width k+m. The prefix has one excess unit and
the suffix one missing unit. The suffix can have arbitrary occupancies
consistent with (1); there is no bounded-occupancy promise on it.

Define A_d by the usual left-to-right gates on any nonnegative d-word,
including words whose mass differs from d. Let A_0 fix the empty word.
For such a word define the integer terminal sum

\[
V_d(u,t)=\sum_{j=0}^{t-1}(A_d^ju)_{d-1},\qquad V_0((),t)=0.
\]

Put

\[
b=k-3,\qquad c=2k-2,\qquad q=b+c=3k-5,
\]

and compute the two shorter powers

\[
y=A_m^b z=(a,w),\qquad w'=A_{m-1}^c w.
\]

**Theorem.** The exact endpoint and terminal count are

\[
\boxed{A_{k+m}^{q}x=(B_{k,0}+(a+1)e_0)\Vert0\Vert w',}    \tag{2}
\]

\[
\boxed{V_{k+m}(x,q)=V_m(z,b)+V_{m-1}(w,c).}               \tag{3}
\]

Thus endpoint, elapsed time q, and terminal-visit parity are retained.
Here “round trip” means that the wave packet returns to the head of
its background. It is generally **not** a return to the original state.
The endpoint contains a packet of mass a+1, instead of one.

## 2. Why the two suffix powers are legitimate

More generally, for deficit h>=0 the domain

\[
\mathcal D_{d,h}=\{u\ge0:\sum u_i=d-h,\
\sum_{i<j}(u_i-1)\ge-h\text{ for every prefix}\}
\]

is invariant under A_d. A gate changes only the surplus of its own
left prefix. A pull increases that surplus; a push decreases it by
one, but a left occupancy at least two puts it at least one above
the preceding prefix surplus. It therefore cannot fall below -h.

Each gate is a permutation on fixed-total-mass pairs. On a pair of
mass s, left occupancy zero is fixed, while positive left occupancies
1,...,s form a cycle. Thus A_d permutes every fixed-mass composition
space, and its forward-invariant finite domains D_(d,h) are permuted too.

The first query is in D_(m,1). After writing y=(a,w), the second query
is in D_(m-1,a). Its mass is m-1-a, and its prefix surpluses are at
least -a. These are smaller-width ordinary sweeps, but they are not
both balanced Catalan inputs. A recursive solver must retain the
deficit parameter rather than silently replace them by the original
balanced problem.

Every nonempty word in D_(d,h) has terminal occupancy at most one:
compare its total surplus -h with the preceding prefix surplus.
The two sums in (3) are therefore genuine bit counts on these inputs.

## 3. The collision absorbs one suffix head

Before time b=k-3, the final background coordinate remains zero in
the outbound wave. Its boundary gate is inert, so the suffix follows
A_m independently. At time b it is exactly y=(a,w).

At this time the wave's extra unit is in the background's stopping
column, one cell before its final zero. During the next sweep, that
column sends one unit into the final background cell. The latter now
has effective occupancy one and pulls the current suffix head a.
After that gate, it contains a+1 units and the suffix head is zero.

The rest of that same sweep applies the ordinary gates to w. Thus
at time b+1 the state is

\[
(B_{k,b}+(a+1)e_{k-1})\Vert0\Vert A_{m-1}w.               \tag{4}
\]

This is the actual interaction: it transfers a units from the suffix
to the wave. No suffix evolution is discarded. Reading a requires the
first shorter power, whose construction cost is part of the algorithm.

## 4. Returning packets have the same clock at every positive mass

The return part of the single-wave proof remains valid with its extra
unit replaced by any positive packet M. At a decrement step, the
background and perturbed cell both send one unit right, retaining
their difference M. At a pull step, the preceding gate pulls the whole
cell in both trajectories and transfers the difference M one cell left.
Neither event's timing depends on M.

In particular the packet in (4), M=a+1, first moves left from the
final background cell to the stopping column. It then follows the
same return positions as the unit wave. For k-1<=t<q its position is

\[
j(t)=\lfloor(q-t)/2\rfloor,
\]

over background phase t-1. The endpoint at time q is background
phase zero with packet M at its head. The final background coordinate
is zero throughout the return after its first pull. Consequently no
further mass crosses into or out of the suffix during this return.

After the collision the suffix head stays zero and its remaining
m-1 cells follow A_(m-1) independently. From the pre-collision time b
to the endpoint q, those remaining cells undergo exactly c=q-b
sweeps, including the collision sweep. This proves (2).

## 5. Terminal-count bookkeeping

For times 0,...,b-1, the full terminal bit equals that of A_m^t z.
For times b,...,q-1, it equals that of A_(m-1)^(t-b) w. At time b
it is already w's terminal bit even though the head a has not yet
been absorbed. Therefore no endpoint correction is necessary, and
splitting the sum at b proves (3).

When m=1, condition (1) forces z=(0), a=0 and w empty. Both sums
vanish and the theorem reduces to the original silent-wave return.
This is the only case where removing the suffix head removes the
physical terminal coordinate itself.

## 6. A constructor with all shorter work charged

`round_trip(k,z,powers)` carries the background as the integer k and
returns `PacketState(k,a+1,(0,)+w')`, together with q, the integer
terminal count, its parity, and the two query dimensions and durations.
It performs no source sweeps and does not materialize the background.
`PacketState.materialize()` expands the explicit physical state in
O(k+m) coordinate work when requested.

The supplied `LiteralTailPowers` implementation discovers each queried
suffix cycle, then skips complete laps using integer division. Its
two queries share a cumulative sweep budget. Exhausting the budget
raises `PowerBudgetExceeded`; no endpoint is returned as if complete.
Recorded sweeps, gates and saved states include cycle discovery.

For an uncapped theoretical bound, a d-cell state of mass M has at
most binom(M+d-1,d-1) possible compositions. In both queries M+d is
at most 2m-1. Thus complete cycle discovery takes O(m 4^m) coordinate
work and storage, plus arithmetic polynomial in m and log(k+1).
There is no dependence on the long background width through a source
orbit table. This bound is exponential in the suffix width and does
not assume a fast black-box power oracle.

For example, z=(1,0,1) is fixed by its three-cell sweep, and (0,1)
is fixed by its two-cell sweep. For every k>=4,

\[
(B_{k,0}+e_0)\Vert101
\xrightarrow[\;3k-5\text{ sweeps}\;]{}
(B_{k,0}+2e_0)\Vert001,
\]

with exactly 3k-5 terminal visits. The constructor needs two suffix
sweeps, totaling three local gates, independently of k. A compact
control uses k=10^100+7; its enormous source state is explicitly not
materialized. This tests a succinct input/output identity, not a
claim to have enumerated or independently replayed that source.

The source interval has only Theta(k) sweeps. Therefore the theorem
alone gives no subexponential canonical counter or asymptotic bound
on a complete orbit. Its value is the exact interaction reduction and
the clearly identified parameter needed by the next transformation.

## 7. Independent audit

The [saved audit](results/wave-suffix-return.json), produced by
[wave_suffix_return_audit.py](wave_suffix_return_audit.py), checks every
deficit-one suffix through width eight at every background width
4,...,12. These are 18,495 complete source-interval checks, with no
sampling of suffixes. Three additional controls use background width
1,000 and eight-cell suffixes. Every endpoint, elapsed clock and
terminal count agrees with separate in-place source replay.

One large control starts from suffix (1,2,0,1,0,1,1,1). At time
2,995 it returns packet three, tail (0,1,0,1,0,1,1,1), and exactly
1,198 terminal visits. Construction uses ten shorter sweeps, totaling
65 gates. Independent source replay uses 2,995 sweeps and 3,015,965
gates. Explicit endpoint materialization additionally writes 1,008
coordinates. These are operation counts with the background supplied
as a parameter, not a total-runtime benchmark on unparsed inputs.

Across all explicit source controls, verification costs 360,390
source sweeps and 14,531,721 source gates. The audit separately records
all shorter-query discovery work, the budget-exhaustion control, and
an astronomical compact-background control. That last control verifies
both small power queries independently and uses the proved identity
for the unmaterialized source; it does not claim a full source replay.

Six tests cover the endpoint identity, exact integer terminal sums,
empty tails after head removal, arbitrary returned packet sizes,
input validation and cumulative budget exhaustion. Six source hashes
are retained. Preliminary interaction probes, 7,500 exploratory source
checks, and unit tests are outside the audit's fresh-work counters.

## 8. The returned packet is not a constant-size mode choice

The output packet a+1 can attain every permitted large scale; in
particular it can equal m. For any k,m take

\[
y=(m-1,0,\ldots,0),\qquad z=A_m^{-(k-3)}y.
\]

The invariant finite domain D_(m,1) contains y and its inverse images.
Then (2) returns packet m and an all-zero suffix. Thus retaining only
the single-unit wave type cannot close this transformation.

This is not an obstruction to an arithmetic controller: the packet
mass needs only O(log m) bits. The [packet-return extension](packet-return-counter.md)
constructs its next excursion when k>=h+2 and closes the family for
all packets when k>=m+2. Its first-return clock and finite controller
give a complete counter on that promise. Literal source iteration is
not needed; canonical coverage remains unresolved.

A simple repeated-doubling extrapolation already fails. Starting
with the k=4 background and appending 0, 10, 110, 1110 respectively
gives primitive periods 7, 15, 31, **33**, as independently replayed
in the audit. The first three values do not justify extending the
recurrence p_next=2p+1. No general period formula for these larger
packets is asserted here.

All initial states here also have conserved prefix color chi=1:
their first triple is 320. They cannot be canonical erodible states.
Applying the local identity inside a canonical computation would need
an additional certificate that its incoming boundary stays inactive
for the whole interval. No such coverage claim is made here.

The remaining task is canonical coverage or a different construction
that reaches that domain. Enlarging the catalogue of suffix examples
alone would not establish it.

# Closed packet returns and an exact counter for long backgrounds

The larger-packet gap in the [one-wave return](wave-suffix-return.md)
can be closed when the three-cycle background is long enough. A packet
of mass h produces a moving train of twos. At the right boundary it
absorbs the suffix head and injects h-1 units into the suffix. One
packet then returns to the head, in the same state family.

For a background of width k and a suffix of width m, the promise
k>=max(4,m+2) gives an exact first-return map on only

\[
\boxed{D_m=C_{m+1}-C_m}
\]

controller states, independently of k. The complete primitive physical
period and terminal count can therefore be computed in

\[
\boxed{16^m\operatorname{poly}(m,\log(k+1))}
\]

bit work on the compact representation. There are no literal source
sweeps. Explicit endpoint construction adds O(k+m) coordinate work.
For fixed m, the primitive period is an affine function of k on each
class of a finite congruence partition.

This is a complete counter for a promised, noncanonical family. Its
prefix has color one, so it is not a counter for p_n. Canonical coverage
remains the outstanding issue; the arithmetic packet family itself
now closes under the proved return map.

Code: [packet_return_counter.py](packet_return_counter.py).
Checks: [test_packet_return_counter.py](test_packet_return_counter.py).

## 1. State family and exact return map

Let B_(k,s), k>=4, be the primitive silent three-cycle background.
Write

\[
X(k,h,z)=(B_{k,0}+he_0)\Vert z,
\]

where h>=1, the tail z has width m and mass m-h, and its prefix
surpluses are at least -h. These are exactly the Catalan states of
this displayed form. Necessarily 1<=h<=m. The integer h and tail z
are the controller state; k is a fixed background parameter.

The single-return theorem needs only k>=max(4,h+2). Closure for every
possible output packet follows from the stronger k>=max(4,m+2).

Define J_m(u)=A_m(u+e_0), using ordinary sweeps on nonnegative words
of any mass. Compute

\[
\begin{aligned}
y&=A_m^{k-3}z=(a,w),\\
u_0&=0\Vert A_{m-1}w,\\
u&=J_m^{h-1}u_0,\\
z'&=A_m^{2k-3}u.
\end{aligned}                                                   \tag{1}
\]

**Theorem.** The first positive return to the packet section is

\[
\boxed{A^{T(k,h)}X(k,h,z)=X(k,a+1,z'),\qquad
T(k,h)=3k+h-6.}                                                \tag{2}
\]

The packet section fixes k and m and consists of all X(k,H,Z) above,
with any positive H. “First” refers to this whole section, not just
return to the original state. In particular summing return clocks
around a controller cycle gives the primitive source period exactly.

## 2. Formation and propagation of the outgoing train

For this paragraph ignore the suffix until the first boundary contact.
Put b=k-3. Up to time b the last background cell is zero, so the
suffix follows its own ordinary sweep independently.

The first k cells of the source at time 0<=t<=b have the following
explicit form, with half-open slices and phases modulo three:

\[
\begin{cases}
(h+2-t)\Vert2^t\Vert B_{k,t}[t+1:k],&t<h-1,\\[1mm]
B_{k,t-h}[0:t-h+2]\Vert2^{h-1}\Vert B_{k,t}[t+1:k],
 &t\ge h-1.
\end{cases}                                                   \tag{3}
\]

The length of each word is k. The condition k>=h+2 ensures b>=h-1:
the full train forms before its right edge reaches the stopping column.

Here is the gate verification. Initially the head is h+2. While it
exceeds three, it decreases by one per sweep, and every following two
receives one unit and sends one unit onward, retaining value two.
At the advancing edge, the next background value is two; the extra
incoming unit makes it three, and its gate leaves two. This extends
the train by one cell, proving the first case of (3).

Once its length is h-1, the train translates right one cell per sweep.
At its trailing boundary, a pair (2,2) becomes (1,3), and the next
gate leaves two. These are the next background phase's values; the
train loses one cell at the left and gains one at the right. Every
interior two again receives and emits one. The finite initial head
cases are the same 320, 222 and 1222 transitions used in the
[single-wave proof](bounded-four-waves.md#2-proof-of-the-wave-formula).
Only cases whose boundary is before the stopping column are used.
For h=1 the train is empty and (3) is exactly that previous formula.

These checks prove (3) directly, including the shortest permitted
backgrounds k=h+2. Away from the train, the two pieces follow their
specified ordinary three-cycle phases.

## 3. The collision is a finite injection burst

At time b the suffix is y=(a,w), the stopping column is one, and
the final background column is zero. The moving train delivers one
unit to the stopping column on each of the next h sweeps. Each time
it sends one unit onward and remains one.

On the first sweep, the final background cell receives one unit and
pulls the suffix head a. It becomes a+1 and the suffix head becomes
zero. The rest of that sweep gives u_0=0||A_(m-1)w.

On each of the next h-1 sweeps, the final background cell receives
one and now has effective value a+2>=2. It sends one into the suffix
and retains a+1. Consequently the suffix undergoes exactly h-1
iterations of J_m, giving u in (1).

After these h sweeps the train has been consumed. The first k cells
are

\[
B_{k,k-3}+(a+1)e_{k-1}.                                    \tag{4}
\]

The background phase is independent of h: at this time t=b+h,
its phase t-h equals k-3. Thus (4) is precisely the reflected-packet
configuration from the single-wave argument, with arbitrary positive
mass a+1.

## 4. Return, closure and the first-return property

Returning packets follow the same clock at every positive mass. At
decrements both the background and perturbed gate send one right,
retaining their difference; a pull transfers the whole difference one
cell left. The packet in (4) takes 2k-3 further sweeps to reach
background phase zero at its head. During these sweeps the boundary
to the suffix is inert, so the suffix becomes A_m^(2k-3)u. This
proves the endpoint and clock in (2).

Mass conservation gives sum z'=m-1-a. The output packet is a+1<=m;
its prefix inequalities follow either from the source Catalan
invariance or directly from the displayed endpoint. Therefore the
whole family closes whenever k>=m+2.

To prove that this is the first return, observe that section membership
requires head at least three and all the other k-1 background cells
to equal their phase-zero values. During the initial head decay, the
third cell is positive after the first sweep, so the section cannot
be reached. At the first fully formed train with h>1, the same check
excludes the sole remaining initial head-three case. For h=1 that
initial configuration is time zero, which is not a positive return.

Thereafter, until the returning packet reaches the first two cells,
the head and its neighbors follow the pure background phase t-h.
Phase zero has head two and hence no positive head packet; phase one
has head one; phase two has second coordinate zero. None is in the
section. When the returning packet is at coordinate one, the head is
respectively two and one during its two possible waiting phases.
Its first arrival at coordinate zero has background phase two, so
the second coordinate is still zero. Only the next sweep, at time
T(k,h), has phase zero and a positive head packet. This excludes
every earlier return and completes the theorem.

## 5. Exact terminal counts

Let V_A(v,t) be the sum of the terminal occupancies before t ordinary
sweeps, with zero for the empty word. Let

\[
V_J(v,r)=\sum_{j=0}^{r-1}(J_m^jv)_{m-1}.
\]

For the interval in (2), the exact source terminal count is

\[
\boxed{V_A(z,k-3)+V_A(w,1)+V_J(u_0,h-1)+V_A(u,2k-3).}     \tag{5}
\]

The four terms cover the independent outbound suffix, the collision
sweep, the injected burst, and the independent return interval.
They use pre-sweep observations consistently. If h>=2 then m>=2,
so adding a unit at the suffix head does not change its terminal
coordinate before the injected sweep. The one-cell suffix case has
h=1, z=(0), and no injections; empty-word counts handle it exactly.

All observed values here are source terminal bits. The suffix mass
never exceeds m-1. This is not an approximation by an averaged signal,
and no midpoint-state reconstruction is needed.

## 6. A complete cycle counter and its complexity

The map (h,z) -> (h+1,z) identifies controller states with Catalan
words of width m+1 whose head is at least two. There are
D_m=C_(m+1)-C_m of them: deleting a head equal to one gives the
excluded C_m states. Because (2) is an exact first-return map for a
finite permutation, the controller map is itself a permutation.

Starting at the supplied controller, iterate (1) until it first returns.
Sum (2) and (5) over those r<=D_m edges. The resulting period is
primitive: an earlier source return would be an earlier return to the
same controller. In particular

\[
P=\sum_{j=0}^{r-1}(3k+h_j-6),\qquad
P\le(3k+m-6)(C_{m+1}-C_m).                                \tag{6}
\]

`count_packet_cycle` implements this counter on compact `PacketState`
inputs. Its cumulative suffix-sweep and controller-return budgets are
separate. An exhausted run reports an incomplete status and no period
or full-cycle terminal count. All cycle discovery and injected sweeps
are charged; no source states or source orbit are constructed.

Each of the two long ordinary power queries has width at most m and
mass at most m-1, hence at most 4^m possible compositions. Literal
cycle discovery and modular skipping cost O(m 4^m) coordinate work.
The collision and at most m-1 injected sweeps cost O(m^2). There
are fewer than 4^(m+1) controller returns, proving the stated
16^m poly(m,log(k+1)) bit bound. Working storage is at most
4^m poly(m,log(k+1)); the outer loop need retain only its initial
and current controller. Counts and elapsed times have O(m+log(k+1))
bits. This is a proved bound on construction, not a zero-cost oracle.

For physical width N=k+m with m=o(N), this is exp(o(N)) counting
on the promised family. It does not establish such a promise for
canonical inputs; those inputs have the wrong conserved prefix color.

## 7. Why the dependence on background width is arithmetic

For fixed m, let L_m be the order of A_m acting on the finite disjoint
union of all nonnegative m-words of mass at most m-1. That union has
binom(2m-1,m) states. Its order is finite and constructible; the counter
does not need to construct it.

Replacing k by k+L_m leaves both long powers in (1) unchanged as maps:
their durations increase by L_m and 2L_m. The collision and injection
steps do not otherwise depend on k. Thus the complete controller
permutation, including every visited packet h_j, depends only on
k modulo L_m. On each such residue class,

\[
\boxed{P(k)=3r\,k+\sum_{j=0}^{r-1}(h_j-6).}              \tag{7}
\]

The integer terminal count is likewise affine along each residue
class: added whole suffix laps contribute fixed visit totals to (5).
This proves a finite congruence description, rather than fitting
period formulas to finitely many widths.

Two small examples illustrate the resulting exact formulas. For m=2,
the controller (1,10) alternates with (2,00), giving

\[
P= (3k-5)+(3k-4)=6k-9\qquad(k\ge4).
\]

The [universal odometer follow-up](universal-odometer.md) uses
k=(3^a+9)/6 to obtain exact primitive periods 3^a for every a>=3.
Together with the single-wave family this realizes every finite cyclic
factor and identifies the subcritical bulk adding machine completely.

For m=3, A_3 has order two on all words of mass at most two. Starting
from (3,000), the controller cycles are

\[
\begin{array}{ll}
k\text{ odd}: &(3,000)\to(1,200)\to(3,000),\\
k\text{ even}:&(3,000)\to(1,200)\to(2,010)\to(1,110)\to(3,000).
\end{array}
\]

Substitution in (1) verifies these finite tables, with parity covering
every k. Hence, for k>=5,

\[
P=\begin{cases}6k-8&k\text{ odd},\\12k-17&k\text{ even}.\end{cases}
\]

## 8. Independent verification

The [saved audit](results/packet-return-counter.json), produced by
[packet_return_counter_audit.py](packet_return_counter_audit.py), covers
all controller states for suffix widths m=1,...,8 at three background
widths each: max(4,m+2), one more, and five more. These 24 complete
domains contain 14,583 controller states. Each controller cycle is
independently replayed as a complete source cycle, giving 2,190
cycle checks across the domains.

At every intermediate source phase, the audit checks whether the
packet section has been reached, and compares all such visits with
the proposed controller trajectory and its clocks. It also excludes
an earlier return to the source root. Thus the checks cover both
primitive periods and the first-return property needed to sum clocks,
as well as integer terminal counts and parity.

Those source replays cost 448,710 sweeps and 8,406,423 gates.
Separate controller-map construction and complete-counter runs each
use 262,433 shorter sweeps and 1,744,414 shorter gates. Both are
charged; neither is treated as a supplied oracle.

The suffix orders L_m are independently certified by enumerating all
compositions of mass at most m-1, not only those reached by a selected
controller. For m=1,...,8 the orders are

    1, 1, 2, 30, 60, 60060, 4084080, 8558471441520.

This costs 8,788 additional suffix sweeps and 58,283 gates. In
particular L_5=60 gives an all-input certificate for the following
compact control. With k=10^100+7, h=1 and z=(1,0,1,1,1), the counter
returns

\[
P=30k-45,\qquad V=12k-18,
\]

in ten controller returns, using 115 suffix sweeps and 450 gates.
The source of width k+5 is not materialized. Two independently replayed
complete source cycles at k=47 and k=107, together with the certified
order 60 and the affine-width theorem, verify this result. It is not
an extrapolation based only on two fitted values.

Seven tests also cover exact single-packet agreement with the previous
rule, empty subqueries, the two- and three-packet period formulas,
invalid promises, and both budget-exhaustion paths. Seven source hashes
are recorded. Preliminary experiments, 7,145 exploratory return checks,
and unit tests are additional work outside the audit's fresh counters.

## 9. Scope relative to canonical counting

The previous missing packet parameter is now handled, and the return
family closes with explicit clock and terminal readout. The restriction
k>=m+2 is substantive: it lets the entire outgoing train form before
the collision and guarantees this for every future packet.

Every complete input here has first triple (h+2,2,0), hence conserved
prefix color one. Canonical roots have color zero. Therefore this
result is not an algorithm for p_n or the physical canonical pulse
count, and no completion of the original goal is claimed.

The remaining algorithmic question is how to obtain a comparable
small controller for a canonical computation, or how to certify use
of this local rule inside a canonical suffix with no incoming signal
throughout the claimed interval. A proof of such coverage would be
needed before transferring the parameter bound (6) to the original
problem. More counts from this already solved family would not supply it.

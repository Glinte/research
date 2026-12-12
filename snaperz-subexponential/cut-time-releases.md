# First returns at a fixed even rank by two smaller ordinary systems

Take n=m+k with m,k positive even and use either alternating even
sector. A release is the following local test on one-based particle
ranks, with sites numbered from zero.

    p_(m-1) = p_m = r,       p_(m+1) = r+1.                         (1)

The first return to this section uses at most 2m+k individual
steps and, possibly, **one simultaneous interval on two independent
smaller systems**. The first determines the duration and the
second determines all the binary choices in the corresponding
[native block](cut-time-native-blocks.md). No erodibility test is
needed. There is also a closed count of all completions by how they
affect the lower state on the next release. Even the duration of the
independent interval is unnecessary for that count.

The [implementation](cut_time_releases.py) gives an exact even
canonical counter. It builds tables only for encountered smaller
states and can choose any proper even mass cut. The table sizes and
number of section visits still need a subexponential bound.

## Coordinates and ordinary factors

Write a release as (y,z). The lower state y consists of the first m
particles in width m, and z consists of the k others in the physical
sites strictly after r. Put delta=m-1-r. The exact coordinate domains
are independent once r is fixed.

* y is a native Catalan state with last pile at least two at site r.
* z has mass k and width k+delta. Its head is positive, each suffix
  has mass at most its width, and pairs starting at even positions
  are good. A leftover last cell must be zero.

Indeed r is the right site of a good pair, or an unpaired even head.
Otherwise the positive pile there would finish an odd cumulative
mass. Thus clipping after it and padding with zeros preserves the
native condition. Read the Catalan bounds on z from the right.
Conversely the occupied part of y followed by z gives precisely (1)
and the required sector, with all prefix inequalities inherited.

Split a parked word z at the first strict deficits of prefix mass,
as in the [anchored forest](cut-time-anchor.md).

    z = v_0 || 0 || v_1 || 0 || ... || 0 || v_delta.

Every factor has **even** width, is Catalan, and if nonempty lies
in sector S_(i mod 2) for factor i. Only v_0 is required nonempty.
These choices are independent. For a factor starting aligned, a
first deficit after odd factor length would require a zero at the
right site of a pair, hence also at its left. The mass up to that
pair is even and cannot equal the odd length. For a factor starting
staggered the mass at every odd length is already even. The final
factor has even length by mass. The separators are zero and give
exactly the pair conditions across the joins, including for empty
factors. Ordinary sweeps leave the separators intact and act on
the factors separately.

## The first-return procedure

Use the [particle letters](native-arch.md) D for motion to the right,
U for motion to the left, and J for a suppressed D. On a release the
previous letter at rank m must have been J. A D would have split
the last two lower particles. A U would either have kept the next
particle joined or left it at least two sites away. Conversely a J
that detaches the following particle gives (1).

Write A for ordinary sweep, P for the sweep stopping before the last
occupied site, and L(z)=A(z+e_0). The full row at any joined phase
consists of the occupied part of y with e extra units in the last
pile, followed by z on the remaining sites. Widths adjust whenever
the last occupied site of y changes.

**Advance.** While the next isolated step A y has letter D, take
that step on y and update

    e = z_0-1,                z <- L(z[1:]).

Stop advancing at the first positive e and go directly to the joined
rule. Otherwise continue. Indeed the pushed lower unit makes the old
head z_0 into z_0+1, the next gate sends one onward and z_0 units
remain at that site. If e=0 the next particle is again one site
ahead. A positive e is even by alignment. The right part still
starts aligned.

**Primitive excursion.** If the first isolated U occurs before an
advance deposits mass, put R equal to the current r. Follow the
ordinary lower A from that U until the last particle first returns
to R, in 2h steps. This exists by periodicity and uses only U and
D by the native condition. Meanwhile the upper suffix is independent
until the final step. For w=A^(2h-1) z the returning singleton
pulls the positive even head w_0 to R. Thus use

    y <- A^(2h) y,       e = w_0,       z <- 0 || A(w[1:]).

The protected site R+1 holds the first particle of z throughout the
2h pre-sweep observations. On observations 0,2,...,2h-2 the next
particle is split from it exactly when the isolated head equals one.
Consequently the h slots of the block are

    DU if (A^(2j) v_0)_0 = 1,      JJ otherwise,     0 <= j < h,    (2)

where v_0 is the first factor of z at the start of the excursion.
The terminal count through this interval comes entirely from the
ordinary last factor, giving zero if it is empty.

**Joined part.** While e>0, test the next isolated lower motion
and apply one of the two rules

| Test | Actual letter | Lower update | Right update | New mass sharing r |
|---|---|---|---|---|
| U | U | A y | 0 followed by A z | e |
| D | J | P y | L(z) | e-1 |

A fall carries the entire pile and clears its position. A suppressed
push remains in the lower part and one unit is injected to the
right. This is the [mass projection rule](controlled-peak-recursion.md).
An isolated genuine stay is impossible since it would also occur at
the physical even rank. The joined part has at most m-1 falls and
exactly the deposited number of J steps. It ends precisely at the
next release. Until the last J the particles have stayed joined,
and before their join no J has occurred. This proves first return,
including cases with U steps interspersed among the J pairs.

## All branches counted without computing the excursion

Let d be the initial D run in the ordinary y trajectory. Write
K=k/2 and F=1+tF^3 with F(0)=1. For fixed y let a count actual
advances and 2u be the deposited mass. The following table counts
all initial z by these branches. Each branch determines the next
lower release state and the elapsed time uniquely.

| Branch | Range | Number |
|---|---|---|
| Deposition on an advance | 1<=a<=d, 1<=u<K | [t^(K-u-1)] F^(delta-a+2u+3) |
| Primitive excursion | a=d, 1<=u<=K | [t^(K-u)] F^(delta-d+2u) |

Use [t^j] F^b = b binom(3j+b,j)/(3j+b) for b>0 by formal inversion.
Thus `branch_counts` takes polynomial work including the computation
of d, even if the return itself is long.

For the proof use the [known sector count](paired-erasure-clocks.md)
F for a single factor, marking pairs of particles by t. All right
inputs give (F-1) F^delta. An advance without deposit bijects
the inputs starting with one onto **all** right inputs of deficit
one smaller. For an output v take I v under the inverse sweep,
decrease its positive even head by one, and prepend one. The new
initial pair is good and the parked condition follows from that of
I v. Here I swaps the two sector orientations on each parked factor.

For any current deficit c, the series for an odd head 2u-1 is

    t^u F^(c+2u).

Indeed for the first factor apply the inverse sweep to get a
staggered factor with even head 2u. Removing this head leaves a
parked aligned tail of deficit 2u-1 with no positivity requirement,
hence 2u freely chosen factors. Conversely prepending the head
gives the required staggered Catalan state, whose sweep has head
2u-1. The original passive factors supply F^c. On a depositing
advance use head 2u+1 and c=delta-a+1. On a primitive excursion
the odd power A^(2h-1) bijects first factors with the staggered
ones. Its output head 2u therefore has the same series as input
head 2u-1, with c=delta-d. This proves the table. Using the counts
independently at successive releases would discard the prescribed
right endpoint.

## A counter with shared tables

The packed root first releases after k steps with

    y=R_m,      z=1^k || 0^(m-1).

Follow section returns until this same pair recurs. Sum durations
and terminal visits, taking pre-sweep observations also on the
short parts. This gives p_n, V_n and hence
T_n=(1+(V_n mod 2))p_n-n+1. For example, run

    from cut_time_releases import Table
    print(Table().count(34, 16))

This uses 19 returns for period 8920. The width-16 lower table has
435 entries, shared with the count at width 36 using that cut.

For each queried lower state immediately after an opening U, store
the first strict rise beyond its current site, with its duration
and endpoint. If the next step is D, one sweep suffices. If it is U,
use that sweep and two successive strict rises. Both exist because
the enclosing return does, and both are shorter queries. This
memoization takes constant many lookups per distinct lower entry.
For each upper factor store powers of A by 2,4,8,... with terminal
counts and the binary head-one observations (2) as concatenation
programs. Each doubling again takes constant many lookups. The
final odd sweep and collision are computed separately.

With B section returns, D distinct lower entries and Q distinct
upper power entries, bit work including construction is

    (B + D + Q) poly(n).

Ordered tables suffice, and all clocks have O(n) bits. In particular
D<=2 [t^(m/2)] F and Q<=O(n) sum_(i<=k/2) [t^i] F. At a cut nearest
the middle this gives

    (B + (27/4)^(n/4)) poly(n).

The bound charges **all** lower and upper tables just once for the
whole lap. The achieved bound can be much smaller when few entries
are used. There is no proof yet that some cut gives subexponential
B+D+Q at all canonical widths.

Run `python -m unittest test_cut_time_releases`. Tests compare the
section predicate, returns, slot choices, counts by branch and
terminal observations at every native row through width twelve,
all even cuts of packed roots through width 26 and a parked-suffix
collision with 3·10^120 slots.
